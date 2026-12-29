"""Two-sector matching, variation pairing, and the coupled energy audit."""

import csv
import json
import math
from pathlib import Path

import numpy as np
import pytest
from threadpoolctl import threadpool_limits

from cf import approach, cli, coupled_replay, dynamics, inner, tensor_replay

ROOT = Path(__file__).resolve().parents[1] / "results"
DATA = ROOT / "coupled"


def table(name, folder=DATA):
    with (folder / f"{name}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


def path_key(r):
    return tuple(r[k] for k in ("material", "strain", "bond", "mesh", "variant"))


def key(r):
    return (*path_key(r), r["phase_deg"])


def test_variations_use_both_responses_and_releases():
    # Hold the total logarithmic derivative and phase fixed. Only the relative
    # branch probabilities and energies differ, giving analytic gain ratios.
    class Boundary:
        radius = 40.0

        def __init__(self, fractions, release):
            self.fractions = np.asarray(fractions)
            self.release = np.asarray(release)

        def react(self, energy):
            L = np.full_like(energy, 0.04 - 1e-5j, dtype=complex)
            beta = -L.imag[:, None] * self.fractions
            return L, beta, np.sqrt(beta)

    task = next(t for t in approach.datasets() if t[3].name == "TiD2")
    rec = inner.load_path(ROOT / "inner", ROOT / "nonlinear", task)
    j0 = {
        "primary": Boundary([0.5, 0.5], [3, 3]),
        "changed": Boundary([0.8, 0.2], [4, 2]),
    }
    j2 = {
        "primary": Boundary([0.25] * 4, [3, 3]),
        "changed": Boundary([0.1, 0.2, 0.2, 0.5], [3, 2]),
    }
    with threadpool_limits(limits=1):
        _, _, _, rows = tensor_replay.run_case(rec, "direct", j0, j2)
        with pytest.raises(ValueError, match="must match"):
            tensor_replay.run_case(rec, "direct", {"primary": j0["primary"]}, j2)
    primary = {r["phase_deg"]: r for r in rows if r["case"] == "primary"}
    changes = [r for r in rows if r["case"] == "changed"]
    assert len(primary) == len(changes) == 4
    for r in changes:
        ref = primary[r["phase_deg"]]
        assert r["log10_events"] == pytest.approx(ref["log10_events"], abs=1e-10)
        for field, ratio in (
            ("log10_j0_gain", 3.6 / 3),
            ("log10_j2_gain", 2.3 / 3),
            ("log10_gain", (3.6 + 5 * 2.3) / 18),
        ):
            assert r[field] - ref[field] == pytest.approx(math.log10(ratio), abs=1e-10)


def test_inventory_and_cli(tmp_path):
    args = cli.parser().parse_args(["coupled"])
    assert args.scattering == Path("results/coupled/scattering")
    assert args.out == Path("run/coupled") and not hasattr(args, "singlet")
    (tmp_path / "convergence.csv").write_text("case\nprimary\nmissing\n")
    with pytest.raises(ValueError, match="convergence.csv"):
        coupled_replay.main(["--scattering", str(tmp_path), "--out", str(tmp_path / "test")])
    with pytest.raises(ValueError, match="overwrite"):
        coupled_replay.rerun(ROOT / "inner", ROOT / "nonlinear", tmp_path, tmp_path)


def test_coupled_replay_one_path(monkeypatch, tmp_path, capsys):
    task = next(t for t in approach.datasets() if t[3].name == "TiD2")
    monkeypatch.setattr(approach, "datasets", lambda: [task])
    cli.main(
        [
            "coupled",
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
    )
    summary = json.loads(capsys.readouterr().out)
    assert summary["all_rows"]["count"] == 16 and summary["thermal_rows"] == 8
    for name in ("driven", "variations"):
        reference = {(key(r), r.get("case")): r for r in table(name)}
        for row in table(name, tmp_path):
            ref = reference[key(row), row.get("case")]
            for field in ("log10_gain", "log10_j2_gain", "log10_j0_gain", "log10_events"):
                assert float(row[field]) == pytest.approx(float(ref[field]), abs=1e-5)


def test_coupled_tables():
    summary = json.loads((DATA / "summary.json").read_text())
    release = 1e6 * np.array(summary["j0_release_mev"] + 2 * summary["j2_release_mev"])
    rows, fine = table("driven"), table("refinement")
    assert len(rows) == len({key(r) for r in rows}) == summary["all_rows"]["count"] == 720
    assert len(fine) == summary["refined"]["count"] == 40
    old = {key(r): r for r in table("driven", ROOT / "tensor")}
    for row in rows + fine:
        counts = 10 ** np.array([float(row[f"log10_{c}"]) for c in tensor_replay.CHANNELS])
        work = float(row["positive_work_ev"])
        if row["levels"] == "40":
            # Changing the weak-loss readout must leave the drive work unchanged.
            assert work == pytest.approx(float(old[key(row)]["positive_work_ev"]), rel=1e-6)
        output = counts * release
        for name, value in (
            ("events", counts.sum()),
            ("p", counts[::2].sum()),
            ("n", counts[1::2].sum()),
            ("output_ev", output.sum()),
            ("gain", output.sum() / work),
            ("j0_gain", output[:2].sum() / work),
            ("j2_gain", output[2:].sum() / work),
        ):
            assert float(row[f"log10_{name}"]) == pytest.approx(math.log10(value), abs=1e-10)
        assert float(row["log10_gain"]) <= float(row["log10_bound"])
    direct = {key(r): r for r in rows if r["variant"] == "direct"}
    changes = table("variations")
    cases = {r["case"] for r in table("convergence", DATA / "scattering")}
    assert len(changes) == len(cases) * len(direct)
    assert {(r["case"], key(r)) for r in changes} == {(c, k) for c in cases for k in direct}
    for r in changes:
        if r["case"] == "primary":
            for field in ("log10_gain", "log10_j0_gain", "log10_j2_gain"):
                assert float(r[field]) == pytest.approx(float(direct[key(r)][field]), abs=1e-10)
    leaders = table("leaders")
    assert len(leaders) == len({r["material"] for r in leaders}) == 10
    assert float(leaders[0]["log10_gain"]) == summary["preferred"]["best"]["log10_gain"]


def test_coupled_equilibrium():
    groups = {}
    for row in table("levels"):
        levels = groups.setdefault(path_key(row), [])
        assert int(row["level"]) == len(levels)
        rates = [10 ** float(row[f"log10_{c}_s"]) for c in tensor_replay.CHANNELS]
        levels.append([float(row["e_ev"]), *rates])
    thermal = table("thermal")
    assert len(groups) == 180 and all(len(g) == 40 for g in groups.values())
    assert len(thermal) == 360
    for r in thermal:
        levels = np.asarray(groups[path_key(r)])
        rates = dynamics.gibbs(levels[:, 0], float(r["temperature_k"])) @ levels[:, 1:]
        np.testing.assert_allclose(
            np.log10(rates),
            [float(r[f"log10_{c}_s"]) for c in tensor_replay.CHANNELS],
            rtol=0,
            atol=1e-9,
        )
        assert math.log10(rates.sum()) == pytest.approx(float(r["log10_rate_s"]), abs=1e-9)


def test_paired_gains_and_window_bounds():
    from cf import coupled_compare

    rows, leaders = coupled_compare.compare(DATA, ROOT / "tensor")
    assert len(rows) == 720 and len(leaders) == 10
    for new, saved in [(rows, table("comparison")), (leaders, table("comparison_leaders"))]:
        assert [{k: str(v) for k, v in r.items()} for r in new] == saved
    bounds = {(r["dataset"], key(r)): r for r in table("window_bound")}
    assert len(bounds) == 760
    for name in ("driven", "refinement"):
        for model in (DATA, DATA / "fixed"):
            for row in table(name, model):
                bound = bounds[name, key(row)]
                assert float(row["positive_work_ev"]) == float(bound["positive_work_ev"])
                assert float(row["log10_gain"]) < float(bound["log10_window_bound"]) < 0
