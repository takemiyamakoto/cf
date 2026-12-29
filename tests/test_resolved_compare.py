"""Independent tests of the paired, three-increase crystal stability criterion."""

import csv
import math

import pytest

from cf import resolved_compare as rc
from cf.study import save_csv


def _read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def _data(root, name="spinors", *, sizes=None):
    folder = root / name
    scattering = folder / "scattering"
    scattering.mkdir(parents=True)
    # The same endpoint belongs to two axes. Names intentionally sort out of order.
    cases = ("z", "a", "b", "c", "primary")
    if sizes is None:
        sizes = range(0, 50, 10)
    else:
        cases = (*[f"point{i}" for i in range(len(sizes) - 1)], "primary")
    archive = [dict(case=c, compact=size) for size, c in zip(sizes, cases, strict=True)]
    save_csv(scattering / "convergence.csv", archive)
    if name in ("spinors", "expanded"):
        sequence = [dict(series="compact", case=r["case"], size=r["compact"]) for r in archive]
        sequence += [dict(series="radial", case=c, size=i + 1) for i, c in enumerate(cases[-3:])]
        save_csv(scattering / "sequence.csv", sequence)
    rows = []
    # Only one step of the coarse PdD drive fails within the final three, through
    # a small minority spin contribution. All gross rates pass over these steps.
    for crystal, mesh, phase, offset in [
        ("PdD", 2, 0, 12),
        ("PdD", 4, 0, -0.1),
        ("PdD", 4, 180, 0),
        ("TiD2", 2, 0, -4),
    ]:
        for i, case in enumerate(cases):
            baseline = -107 + offset
            if i == 0:
                baseline += 1 if phase == 0 else -1
            minority = 0.05 if (crystal == "PdD" and mesh == 2 and i >= 2) else 0.049
            total = 0.951 + minority
            rows.append(
                dict(
                    material=crystal,
                    strain=0.02,
                    bond="4-5",
                    mesh=mesh,
                    variant="direct",
                    levels=40,
                    dx_a=0.003,
                    steps=50,
                    phase_deg=phase,
                    case=case,
                    log10_gain=baseline + math.log10(total),
                    log10_j0_gain=baseline + math.log10(minority),
                    log10_j2_gain=baseline + math.log10(0.951),
                    log10_events=baseline + math.log10(total) - 8,
                )
            )
    save_csv(folder / "variations.csv", rows[::-1])
    save_csv(folder / "driven.csv", [r for r in rows if r["case"] == "primary"])
    return folder


def test_shift_in_one_spin_component_and_coarse_drive_counts(tmp_path):
    result = rc.assess(_data(tmp_path))
    main, short = result["stability"]
    assert (main["status"], main["passed"], main["settings"]) == ("unstable", 3, 4)
    assert main["tested"] == 3 and main["increases"] == 4
    assert main["max_j0_gain_change_pct"] == pytest.approx(100 * (0.05 / 0.049 - 1))
    assert main["max_gain_change_pct"] == pytest.approx(0.1)
    assert main["max_events_change_pct"] == pytest.approx(0.1)
    assert main["max_j2_gain_change_pct"] == pytest.approx(0)
    assert main["max_log10_gain"] > main["preferred_log10_gain"] + 11
    assert short["status"] == "insufficient" and short["passed"] is None
    assert [(r["material"], r["status"]) for r in result["crystals"][:2]] == [
        ("PdD", "unstable"),
        ("TiD2", "stable"),
    ]
    assert [r["passed"] for r in result["steps"][:4]] == [0, 3, 4, 4]
    assert len(result["comparison"]) == 4 * (4 + 2)
    assert result["comparison"][0]["gain_change_pct"] == pytest.approx(90)
    # Never switch to the better-looking phase on a smaller basis.
    traces = [r for r in result["traces"] if r["series"] == "compact" and r["material"] == "PdD"]
    assert [(r["mesh"], r["phase_deg"]) for r in traces] == [("4", "180")] * 5
    assert [r["case"] for r in traces] == ["z", "a", "b", "c", "primary"]


@pytest.mark.parametrize("metric", rc.LOGS)
def test_inclusive_boundary_fails_for_every_metric(tmp_path, metric):
    folder = _data(tmp_path, "nested")
    rows = _read(folder / "variations.csv")
    for r in rows:
        if r["material"] == "TiD2" and r["case"] == "a":
            r[metric] = float(r[metric]) - math.log10(1.01)
    save_csv(folder / "variations.csv", rows)
    result = rc.assess(folder)
    assert result["crystals"][1]["status"] == "unstable"
    assert result["crystals"][1]["max_change_pct"] == pytest.approx(1)


@pytest.mark.parametrize("fault", ["missing", "dup", "steps", "primary", "nonfinite", "sequence"])
def test_reject_bad_input(tmp_path, fault):
    folder = _data(tmp_path)
    path = folder / "variations.csv"
    rows = _read(path)
    if fault == "missing":
        rows.pop()
    if fault == "dup":
        rows.append(rows[-1])
    if fault == "steps":
        rows[0]["steps"] = 21
    if fault == "primary":
        rows[0]["log10_gain"] = -110
    if fault == "nonfinite":
        rows[-1]["log10_events"] = "nan"
    if fault == "sequence":
        path = folder / "scattering/sequence.csv"
        rows = _read(path)
        rows[1]["size"] = 0
    save_csv(path, rows)
    with pytest.raises(ValueError):
        rc.assess(folder)


def test_render_selected_folder(tmp_path):
    _data(tmp_path, "nested")
    out = tmp_path / "reports"
    rc.main(["--source", str(tmp_path), "--out", str(out), "--series", "nested"])
    assert (out / "stability.png").read_bytes().startswith(b"\x89PNG")
    assert _read(out / "stability.csv")[0]["model"] == "nested"
    assert len(_read(out / "comparison.csv")) == 16


def test_expanded_plot_and_default_selection(tmp_path, monkeypatch):
    sizes = range(256, 2817, 256)
    _data(tmp_path, "expanded", sizes=sizes)
    _data(tmp_path, "nested")
    _data(tmp_path, "spinors")
    out = tmp_path / "reports"
    figures = []
    save = rc.Figure.savefig

    def capture(fig, *args, **kwargs):
        figures.append(fig)
        save(fig, *args, **kwargs)

    monkeypatch.setattr(rc.Figure, "savefig", capture)
    cli = ["--source", str(tmp_path), "--out", str(out)]
    rc.main([*cli, "--series", "expanded"])
    summary = _read(out / "stability.csv")
    assert {r["model"] for r in summary} == {"expanded"}
    assert summary[0]["increases"] == "10" and summary[0]["series"] == "compact"
    assert (out / "stability.png").read_bytes().startswith(b"\x89PNG")
    fig = figures.pop()
    assert "Expanded closed channels" in fig.texts[1].get_text()
    headers = [t.get_text() for t in fig.axes[-1].texts if " → " in t.get_text()]
    assert headers == [f"{a} → {b}" for a, b in zip(sizes, sizes[1:])]
    # Supplying no --series keeps the earlier two-family replay and plot.
    rc.main(cli)
    assert {r["model"] for r in _read(out / "stability.csv")} == {"nested", "spinors"}
    assert "S and D cluster waves" in figures.pop().texts[1].get_text()


def test_conservative_percent_labels():
    assert rc._percent(0.0, conservative=True) == "0%"
    assert rc._percent(0.005, conservative=True) == "<0.01%"
    assert rc._percent(0.5001, conservative=True) == "0.51%"
    assert rc._percent(0.9901, conservative=True) == "<1%"
    assert rc._percent(rc.LIMIT_PCT, conservative=True) == "1.00%"
    assert rc._percent(1.0001, conservative=True) == "1.01%"
    assert rc._percent(124.05, conservative=True) == "125%"
    assert rc._percent(1.331e6, conservative=True) == "1.34e+6%"
