"""Independently check the published progression from the per-mode tables."""

import csv
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("progress", ROOT / "examples/momentum_progress.py")
report = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(report)


def test_published_steps():
    data = ROOT / "results/refined"
    assert (data / "momentum.md").read_text() == report.render(data) + "\n"
    assert len(report.progress(data)) == 39


def test_large_falls_are_not_capped_at_one_hundred_percent(tmp_path):
    cols = "material path mesh quadrature case temperature_k "
    for mode, extra in (("driven", ("0",)), ("thermal", ())):
        rows = [
            ("PdD", "test", mesh, "finest", "n", 300, *extra, log)
            for mesh, log in ((2, -90.0), (4, -97.0), (6, -96.5))
        ]
        _write(tmp_path, f"{mode}.csv", cols + "phase_deg " * len(extra) + "log10_rate_s", rows)
    fall, rise = 100 * (1 - 1e-7), 100 * (10**0.5 - 1)
    key = "PdD", "test"
    result = report.factors(tmp_path, [(key, 6, {4: fall, 6: rise}, 0)])[key]
    assert result == pytest.approx({4: -7.0, 6: 0.5})
    assert [report._ratio(v) for v in result.values()] == ["÷ 1.0 × 10⁷", "× 3.162"]
    with pytest.raises(ValueError, match="disagree"):
        report.factors(tmp_path, [(key, 4, {4: 50.0}, 0)])


def test_minimum_work_deduplicates_equilibria_and_skips_stable_paths(tmp_path):
    rows = [
        (("A", "first"), 6, {}, 1),
        (("A", "second"), 6, {}, 0),
        (("A", "finished"), 8, {}, 3),
        (("A", "strained"), 6, {}, 2),
    ]
    for (material, name), mesh, *_ in rows:
        folder = tmp_path / "outer" / f"k{mesh}" / name
        folder.mkdir(parents=True)
        surface = dict(
            mesh=mesh,
            material=material,
            strain=0.02 if name == "strained" else 0,
            points=[dict(kind=k) for k in ("scf", "scf", "symmetry")],
        )
        (folder / "surface.json").write_text(json.dumps(surface))
    # At 8 the unstrained equilibrium is available. At 10 two paths need
    # the same new equilibrium. At 12 only the second path remains.
    assert report.minimum_work(tmp_path, rows) == {8: 4, 10: 3, 12: 2}


def _write(tmp_path, file, cols, rows):
    with (tmp_path / file).open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(cols.split())
        writer.writerows(rows)


@pytest.mark.parametrize("missing", [False, True])
def test_both_modes_required_and_one_percent_resets(tmp_path, missing):
    def key(mode):
        return ("PdD", "test", mode, "outer", "finest")

    cols = "material path mode axis fixed current "
    _write(
        tmp_path,
        "paths.csv",
        cols + "status",
        [(*key("thermal"), 10, "unstable"), (*key("driven"), 10, "stable")],
    )
    steps = []
    for m in [4, 6, 8, 10]:
        for mode in ["driven", "thermal"]:
            value = 1.0 if mode == "thermal" and m == 6 else 0.03
            steps.append((*key(mode), m, m - 2, value, value < 1))
    _write(
        tmp_path,
        "steps.csv",
        cols + "prior max_change_pct passed",
        steps[:-1] if missing else steps,
    )
    if missing:
        with pytest.raises(ValueError, match="incomplete"):
            report.progress(tmp_path)
    else:
        assert report.progress(tmp_path)[0][-1] == 2
