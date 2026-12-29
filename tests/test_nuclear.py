"""Independent checks on branch flux, crystal matching and energy accounting."""

import csv
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import angstrom, femto, hbar, physical_constants

from cf import approach, chiral, cli, dynamics, four_body, inner, nuclear, pair

ROOT = Path(__file__).resolve().parents[1] / "results"
DATA = ROOT / "nuclear"


def table(name, src=DATA):
    with (src / f"{name}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def key(row):
    return tuple(row[k] for k in ("material", "strain", "bond", "mesh", "variant"))


def driven_key(row):
    return (*key(row), row["phase_deg"])


def test_phase_and_branch_addition():
    amplitude = np.array([[1, 1j], [1, -1j]])
    ket = np.array([1, -1j]) / math.sqrt(2)
    density = np.outer(ket, ket.conj())
    np.testing.assert_allclose(
        nuclear.events(amplitude, 0.99 * density + 0.01 * np.eye(2) / 2), [1.99, 0.01]
    )
    np.testing.assert_allclose(nuclear.events(amplitude, np.diag(density.diagonal())), [1, 1])
    with pytest.raises(ArithmeticError):
        nuclear.events(amplitude, -np.eye(2))


def test_readout_does_not_use_contact_normalization(monkeypatch):
    task = next(t for t in approach.datasets() if t[3].name == "TiD2")
    record = inner.load_path(ROOT / "inner", ROOT / "nonlinear", task)
    bd = {"primary": four_body.load(DATA / "scattering/primary.npz")}
    first = nuclear.run_case(record, "direct", bd)[1]
    monkeypatch.setattr(pair, "CONTACT_A3_S", pair.CONTACT_A3_S * 1e20)
    old = chiral.coefficients
    monkeypatch.setattr(chiral, "coefficients", lambda case="central": np.array(old(case)) * 1e10)
    second = nuclear.run_case(record, "direct", bd)[1]
    for a, b in zip(first, second, strict=True):
        for k in ("log10_p", "log10_n", "log10_gain", "log10_bound", "positive_work_ev"):
            assert b[k] == a[k]
        assert b["log10_old_gain"] - a["log10_old_gain"] == pytest.approx(20)
        assert b["log10_chiral_gain"] - a["log10_chiral_gain"] == pytest.approx(10)


def test_density_history():
    s = pair.solve(2.2, 100, 0.4)
    with pytest.raises(ValueError):
        dynamics.propagate(s, dynamics.Drive(), integrated_density=np.zeros((12, 12)))
    integral = np.empty((12, 12), complex)
    result = dynamics.propagate(s, dynamics.Drive(coupling=0), integrated_density=integral)
    expected = np.diag(dynamics.gibbs(s.energies_ev, dynamics.Drive().temperature_k))
    np.testing.assert_allclose(integral / (result.times_fs[-1] * 1e-15), expected, atol=1e-13)


def test_offline_command(monkeypatch, tmp_path, capsys):
    task = next(t for t in approach.datasets() if t[3].name == "TiD2")
    monkeypatch.setattr(approach, "datasets", lambda: iter([task]))
    args = [
        "nuclear",
        "--source",
        str(ROOT / "inner"),
        "--outer",
        str(ROOT / "nonlinear"),
        "--scattering",
        str(DATA / "scattering"),
        "--out",
        str(tmp_path),
        "--verify",
    ]
    cli.main(args)
    out = json.loads(capsys.readouterr().out)
    assert out["direct"]["count"] == 4
    assert len(table("variations", tmp_path)) == 48
    previous = {driven_key(r): r for r in table("driven")}
    for row in table("driven", tmp_path):
        ref = previous[driven_key(row)]
        for field in ("log10_gain", "log10_bound", "log10_chiral_gain", "log10_p", "log10_n"):
            assert float(row[field]) == pytest.approx(float(ref[field]), abs=1e-5)
    with pytest.raises(SystemExit):
        cli.main(args + ["--out", str(ROOT / "inner")])


def test_all_level_fluxes_and_thermal_rates():
    bd = four_body.load(DATA / "scattering/primary.npz")
    records = table("levels")
    assert len(records) == len({(key(r), r["level"]) for r in records}) == 7200
    speed = hbar / (physical_constants["deuteron mass"][0] / 2 * angstrom * femto)
    groups = {}
    for r in records:
        vals = groups.setdefault(key(r), [])
        assert int(r["level"]) == len(vals)
        u, p, q = [math.exp(float(r[x])) for x in ("ln_u_match", "ln_P", "ln_Q_fm")]
        losses = np.array([float(r["loss_p_fm_inv"]), float(r["loss_n_fm_inv"])])
        L = complex(float(r["L_real_fm_inv"]), -sum(losses))
        assert L.real >= 0 and min(losses) > 0
        rates = speed * losses * (u / abs(p + q * L)) ** 2 / 9
        np.testing.assert_allclose(
            np.log10(rates), [float(r["log10_p_s"]), float(r["log10_n_s"])], atol=1e-9, rtol=0
        )
        bound = speed * u * u / (2 * p * q)
        assert sum(rates) < bound
        assert math.log10(bound) == pytest.approx(float(r["log10_bound_s"]), abs=1e-10)
        vals.append((float(r["e_ev"]), *rates))
    assert len(groups) == 180
    thermal = table("thermal")
    assert len(thermal) == 360
    for row in thermal:
        energies, p, n = np.array(groups[key(row)]).T
        occ = dynamics.gibbs(energies, float(row["temperature_k"]))
        rates = np.array([occ @ p, occ @ n])
        assert math.log10(sum(rates)) == pytest.approx(float(row["log10_rate_s"]), abs=1e-9)
        assert math.log10(bd.release @ rates * 1e6) == pytest.approx(
            float(row["log10_output_ev_s"]), abs=1e-9
        )


def test_gain_summary():
    bd = four_body.load(DATA / "scattering/primary.npz")
    summary = json.loads((DATA / "summary.json").read_text())
    rows = table("driven")
    old = {driven_key(r): r for r in table("driven", ROOT / "inner")}
    assert len(rows) == len({driven_key(r) for r in rows}) == 720
    check = table("refinement")
    assert len(check) == summary["refined"]["count"]
    for row in rows + check:
        counts = 10 ** np.array([float(row["log10_p"]), float(row["log10_n"])])
        work = float(row["positive_work_ev"])
        gain = math.log10(counts @ bd.release * 1e6 / work)
        assert math.log10(sum(counts)) == pytest.approx(float(row["log10_events"]), abs=1e-10)
        assert gain == pytest.approx(float(row["log10_gain"]), abs=1e-10)
        assert gain < float(row["log10_bound"])
        assert float(row["net_work_ev"]) == pytest.approx(
            float(row["residual_ev"]) + float(row["heat_ev"]), abs=1e-12
        )
        if int(row["levels"]) == 40:
            ref = old[driven_key(row)]
            assert float(ref["log10_gain"]) == pytest.approx(float(row["log10_old_gain"]), abs=1e-8)
            ratio = np.array([50.8, 51.0]) @ nuclear.physical_releases() / (110 * 3.65)
            assert float(row["log10_chiral_gain"]) == pytest.approx(
                float(ref["log10_gain"]) + math.log10(ratio), abs=1e-8
            )
    assert summary["all_rows"]["parity_count"] == sum(float(r["log10_gain"]) >= 0 for r in rows)
    leaders = table("leaders")
    assert len(leaders) == len({r["material"] for r in leaders}) == 10
    best = summary["preferred"]["best"]
    assert float(leaders[0]["log10_gain"]) == best["log10_gain"]
    variations = table("variations")
    assert len(variations) == 2160
    assert max(float(r["log10_gain"]) for r in variations) == summary["max_log10_nuclear_variation"]
