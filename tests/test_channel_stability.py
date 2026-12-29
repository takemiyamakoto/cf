"""Validate coherent partial counts and fixed-setting convergence windows."""

import math
from pathlib import Path
from shutil import copyfile

import numpy as np
import pytest

from cf import approach, coupled, extended_replay, inner, nonlinear, study, tensor_replay
from cf import channel_stability as cs
from cf.inner_figure import _read

ROOT = Path(__file__).resolve().parents[1] / "results"
SOURCE = ROOT / "interior/expanded/scattering"


def _scan(values, channel, mode, material="a"):
    cases = ["primary", *(f"case{k}" for k in range(1, len(values)))]
    rows = []
    for case, value in zip(cases, values, strict=True):
        for mesh, base in ((2, -75.0), (4, -150.0)):
            r = dict.fromkeys(cs.KEY, 1)
            r.update(material=material, mesh=mesh, case=case, temperature_k=300.0)
            if mode == "driven":
                r["phase_deg"] = 90.0
            r.update(dict.fromkeys(cs.LOGS, base))
            if mesh == 4:
                r[f"log10_{channel}_s"] += math.log10(value)
            rows.append(r)
    return rows, {"scan": list(enumerate(cases))}


@pytest.mark.parametrize("mode", ["driven", "thermal"])
@pytest.mark.parametrize("channel", cs.RATES)
def test_span_uses_fixed_settings_and_each_partial_matters(mode, channel):
    # Two meshes differ by 75 orders of magnitude, yet only a single path
    # changes across cases. A 1% tie anywhere in the final window fails.
    rows, seq = _scan([3.0, 1.0, 1.01, 1.01, 1.01], channel, mode)
    other, _ = _scan([1.0] * 5, channel, mode, material="b")
    (a, b), steps = cs.summarize(mode, rows + other, seq)
    assert len(steps) == 8
    assert a["settings"] == 2 and a["tested"] == 3 and a["passed"] == 1
    assert a["status"] == "unstable" and a["max_change_pct"] == pytest.approx(1.0)
    assert a["max_span_pct"] == pytest.approx(200.0)
    assert a["worst_span_channel"] == a["worst_change_channel"] == channel
    assert b["passed"] == 2 and b["status"] == b["span_status"] == "stable"
    assert b["max_span_pct"] == 0.0


def test_cumulative_drift_and_insufficient_window():
    rows, seq = _scan([1.0, 1.005, 1.010, 1.015], "j0_n", "driven")
    (a,), steps = cs.summarize("driven", rows, seq)
    assert a["status"] == "stable" and a["span_status"] == "unstable"
    assert a["max_span_pct"] == pytest.approx(1.5)
    assert a["max_change_pct"] == pytest.approx(0.5)
    assert all(r["step_below_one_percent"] for r in steps)
    (a,), _ = cs.summarize("driven", rows, {"short": seq["scan"][1:]})
    assert a["status"] == "insufficient" and a["passed"] is None
    with pytest.raises(ValueError, match="missing"):
        cs.summarize("driven", rows[:-1], seq)
    with pytest.raises(ValueError, match="duplicated"):
        cs.summarize("driven", rows + rows[-1:], seq)
    rows[-1]["log10_j0_p_s"] = float("nan")
    with pytest.raises(ValueError, match="nonfinite"):
        cs.summarize("driven", rows, seq)


def test_cached_case_and_independent_density_contraction(tmp_path, monkeypatch):
    # Use one fresh path and two existing nuclear models. No local scratch
    # trajectories or platform-specific archived vibrational data required.
    task = next(t for t in approach.datasets() if t[3].name == "TiD2")
    monkeypatch.setattr(approach, "datasets", lambda: [task])
    monkeypatch.chdir(ROOT.parent)
    src = tmp_path / "expanded"
    cache = tmp_path / "cache"
    folder = src / "scattering"
    folder.mkdir(parents=True)
    case = next(r["case"] for r in _read(SOURCE / "sequence.csv") if r["case"] != "primary")
    names = [case, "primary"]
    for name in names:
        copyfile(SOURCE / f"{name}.npz", folder / f"{name}.npz")
    study.save_csv(folder / "convergence.csv", [dict(case=x) for x in names])
    study.save_csv(
        folder / "sequence.csv", [dict(series="demo", case=x, size=k) for k, x in enumerate(names)]
    )
    record = inner.load_path(ROOT / "inner", ROOT / "nonlinear", task)
    state = extended_replay._trajectory(cache, record, "direct", nonlinear.Mesh())
    pairs = {name: coupled.load(folder / f"{name}.npz") for name in names}
    thermal, driven, levels, variations = tensor_replay.run_case(
        record,
        "direct",
        {k: p[0] for k, p in pairs.items()},
        {k: p[1] for k, p in pairs.items()},
        trajectory=state,
    )
    for name, rows in (("thermal", thermal), ("driven", driven), ("variations", variations)):
        study.save_csv(src / f"{name}.csv", rows)

    def no_rebuild(*args, **kwargs):
        raise AssertionError("trajectory not reused")

    monkeypatch.setattr(extended_replay, "_calculate", no_rebuild)
    cs.main(["--source", str(src), "--cache", str(cache), "--jobs", "1"])
    estimates = _read(src / "channel_driven.csv")
    assert len(estimates) == 8 and len(_read(src / "channel_thermal.csv")) == 4
    assert {r["mode"] for r in _read(src / "channel_stability.csv")} == {"thermal", "driven"}
    a = np.array(
        [
            [10 ** (0.5 * r[f"log10_{ch}_s"]) * np.exp(1j * r[f"phase_{ch}_rad"]) for r in levels]
            for ch in tensor_replay.CHANNELS
        ]
    )
    coherent = []
    for row in estimates:
        if row["case"] != "primary":
            continue
        density, work = state.observe(float(row["phase_deg"]))
        counts = np.diag(a @ density @ a.conj().T).real
        coherent.append(np.max(abs(counts / (abs(a) ** 2 @ density.diagonal().real) - 1.0)))
        for ch, value in zip(tensor_replay.CHANNELS, counts, strict=True):
            assert float(row[f"log10_{ch}"]) == pytest.approx(math.log10(value), abs=1e-9)
            rate = value / (work["duration_fs"] * 1e-15)
            assert float(row[f"log10_{ch}_s"]) == pytest.approx(math.log10(rate), abs=1e-9)
    assert max(coherent) > 1e-8
    # Alter an individual thermal component without changing any total.
    rates = _read(src / "channel_thermal.csv")
    rates[0]["log10_d1_n_s"] = 0.0
    study.save_csv(src / "thermal_variations.csv", rates)
    with pytest.raises(ArithmeticError, match="d1_n"):
        cs.render(src, cache)
    with pytest.raises(ValueError, match="separate"):
        cs.render(src, src)
