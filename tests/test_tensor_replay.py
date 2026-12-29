"""Spin averaging, branch currents and the tensor replay energy budget."""

import csv
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import angstrom, femto, hbar, physical_constants
from threadpoolctl import threadpool_limits

from cf import approach, cli, dynamics, four_body, inner, tensor_replay

ROOT = Path(__file__).resolve().parents[1] / "results"
DATA = ROOT / "tensor"
J0 = ROOT / "nuclear/scattering/primary.npz"


def table(name, directory=DATA):
    with (directory / f"{name}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


def key(r):
    return tuple(r[k] for k in ("material", "strain", "bond", "mesh", "variant"))


def driven_key(r):
    return (*key(r), r["phase_deg"])


def test_unpolarized_spin_and_orthogonal_exit_channels():
    """Split the same physical current into two opposite-phase orthogonal exits."""
    task = next(t for t in approach.datasets() if t[3].name == "TiD2")
    record = inner.load_path(ROOT / "inner", ROOT / "nonlinear", task)
    singlet = four_body.load(J0)

    class Split:
        radius = singlet.radius
        release = 0.75 * singlet.release

        def react(self, energy):
            L, beta, a = singlet.react(energy)
            return L, np.tile(beta / 2, 2), np.hstack((a, -a)) / math.sqrt(2)

    with threadpool_limits(limits=1):
        thermal, driven, _, changes = tensor_replay.run_case(
            record, "direct", singlet, {"primary": Split()}
        )
    for row in thermal + driven:
        suffix = "_s" if "phase_deg" not in row else ""
        for product in ("p", "n"):
            j0 = row[f"log10_j0_{product}{suffix}"]
            for spin in ("d1", "d3"):
                assert row[f"log10_{spin}_{product}{suffix}"] - j0 == pytest.approx(math.log10(2.5))
            assert row[f"log10_{product}{suffix}"] - j0 == pytest.approx(math.log10(6))
    for row in driven + changes:
        assert row["log10_j2_gain"] - row["log10_j0_gain"] == pytest.approx(math.log10(3.75))
        assert row["log10_gain"] - row["log10_j0_gain"] == pytest.approx(math.log10(4.75))


def test_offline_replay(monkeypatch, tmp_path, capsys):
    task = next(t for t in approach.datasets() if t[3].name == "TiD2")
    monkeypatch.setattr(approach, "datasets", lambda: [task])
    args = [
        "tensor",
        "--source",
        str(ROOT / "inner"),
        "--outer",
        str(ROOT / "nonlinear"),
        "--scattering",
        str(DATA / "scattering"),
        "--singlet",
        str(J0),
        "--out",
        str(tmp_path),
        "--verify",
    ]
    cli.main(args)
    summary = json.loads(capsys.readouterr().out)
    assert summary["all_rows"]["count"] == 16
    assert summary["thermal_rows"] == 8
    previous = {driven_key(r): r for r in table("driven")}
    for row in table("driven", tmp_path):
        ref = previous[driven_key(row)]
        for field in ("log10_gain", "log10_j2_gain", "log10_j0_gain", "log10_bound"):
            assert float(row[field]) == pytest.approx(float(ref[field]), abs=1e-5)
    with pytest.raises(SystemExit):
        cli.main(args + ["--out", str(DATA / "scattering")])


def test_level_currents_and_thermal_average():
    speed = hbar / (physical_constants["deuteron mass"][0] / 2 * angstrom * femto)
    groups = {}
    for r in table("levels"):
        levels = groups.setdefault(key(r), [])
        assert int(r["level"]) == len(levels)
        rates = []
        for tag, multiplicity, names in (
            ("j0", 1, ("j0_p", "j0_n")),
            ("j2", 5, ("d1_p", "d1_n", "d3_p", "d3_n")),
        ):
            u, p, q = [math.exp(float(r[f"ln_{tag}_{k}"])) for k in ("u_match", "P", "Q_fm")]
            beta = np.array([float(r[f"loss_{c}_fm_inv"]) for c in names])
            L = complex(float(r[f"L_{tag}_real_fm_inv"]), -beta.sum())
            assert L.real >= 0 and beta.min() > 0
            values = speed * beta * (u / abs(p + q * L)) ** 2 * multiplicity / 9
            np.testing.assert_allclose(
                np.log10(values), [float(r[f"log10_{c}_s"]) for c in names], atol=1e-9, rtol=0
            )
            rates.extend(values)
        assert math.log10(sum(rates)) <= float(r["log10_bound_s"])
        levels.append((float(r["e_ev"]), *rates))
    assert len(groups) == 180 and all(len(g) == 40 for g in groups.values())
    thermal = table("thermal")
    assert len(thermal) == 360
    for row in thermal:
        data = np.array(groups[key(row)])
        weights = dynamics.gibbs(data[:, 0], float(row["temperature_k"]))
        expected = weights @ data[:, 1:]
        np.testing.assert_allclose(
            np.log10(expected),
            [float(row[f"log10_{c}_s"]) for c in tensor_replay.CHANNELS],
            atol=1e-9,
            rtol=0,
        )
        assert float(row["log10_rate_s"]) == pytest.approx(math.log10(expected.sum()), abs=1e-9)


def test_combined_archive_gain():
    summary = json.loads((DATA / "summary.json").read_text())
    q = 1e6 * np.array(summary["j0_release_mev"] + 2 * summary["j2_release_mev"])
    rows, refined = table("driven"), table("refinement")
    assert len(rows) == len({driven_key(r) for r in rows}) == 720
    assert len(refined) == summary["refined"]["count"] == 40
    previous = {driven_key(r): r for r in table("driven", ROOT / "nuclear")}
    for row in rows + refined:
        counts = 10 ** np.array([float(row[f"log10_{c}"]) for c in tensor_replay.CHANNELS])
        work = float(row["positive_work_ev"])
        for name, values in (("p", counts[::2]), ("n", counts[1::2]), ("events", counts)):
            assert math.log10(values.sum()) == pytest.approx(float(row["log10_" + name]), abs=1e-10)
        gains = counts * q / work
        for name, values in (("j0_", gains[:2]), ("j2_", gains[2:]), ("", gains)):
            assert math.log10(values.sum()) == pytest.approx(
                float(row[f"log10_{name}gain"]), abs=1e-10
            )
        assert float(row["log10_gain"]) < float(row["log10_bound"])
        assert float(row["net_work_ev"]) == pytest.approx(
            float(row["residual_ev"]) + float(row["heat_ev"]), abs=1e-12
        )
        if row["levels"] == "40":
            old = previous[driven_key(row)]
            assert float(row["log10_j0_gain"]) == pytest.approx(float(old["log10_gain"]), abs=1e-5)
    assert summary["all_rows"]["parity_count"] == sum(float(r["log10_gain"]) >= 0 for r in rows)
    for name, column, factor in (("quintet", "j2", 9 / 5), ("singlet", "j0", 9)):
        pure = max(float(r[f"log10_{column}_gain"]) for r in rows) + math.log10(factor)
        assert summary["all_rows"][f"max_log10_pure_{name}"] == pytest.approx(pure)
    leaders = table("leaders")
    assert len(leaders) == len({r["material"] for r in leaders}) == 10
    assert float(leaders[0]["log10_gain"]) == summary["preferred"]["best"]["log10_gain"]
    variations = table("variations")
    assert len(variations) == 180 * len(list((DATA / "scattering").glob("*.npz")))
    assert max(float(r["log10_gain"]) for r in variations) == summary["max_log10_nuclear_variation"]
