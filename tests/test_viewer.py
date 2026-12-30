import base64
import csv
import json
import re
from importlib.resources import files
from pathlib import Path

import numpy as np
import pytest

from cf import dynamics, inner, nonlinear, pair, refined_nuclear, refined_replay, viewer

ROOT = Path(__file__).parents[1]
REFINED = ROOT / "results/refined"
PAGE = ROOT / "docs/viewer.html"


@pytest.fixture(scope="module")
def page():
    text = PAGE.read_text("utf-8")
    match = re.search(r'<script type="application/json" id="data">(.*?)</script>', text, re.S)
    return text, json.loads(match[1])


@pytest.fixture(scope="module")
def archive():
    with (REFINED / "driven.csv").open(encoding="utf-8", newline="") as f:
        return {
            (r["path"], float(r["phase_deg"])): r
            for r in csv.DictReader(f)
            if r["case"] == refined_nuclear.LARGEST.name
            and r["mesh"] == "6"
            and r["quadrature"] == "finest"
        }


def _values(packed, dtype):
    return packed["scale"] * np.frombuffer(base64.b64decode(packed["data"]), dtype)


def test_replayed_density_matches_propagation():
    spectrum = pair.solve(2.2, 100.0, 0.4, levels=12, dx_a=0.004)
    drive = dynamics.Drive(phase_deg=90.0, steps_per_cycle=40)
    trace = dynamics.propagate(spectrum, drive)
    states = list(viewer.density_history(spectrum, drive, trace))
    assert [i for i, _ in states] == list(range(len(trace.times_fs)))
    np.testing.assert_allclose(states[-1][1], trace.rho, atol=1e-12)
    trace.mean_a[7] += 1e-6
    with pytest.raises(ArithmeticError, match="driven trajectory"):
        list(viewer.density_history(spectrum, drive, trace))


def test_quantiles_recover_a_gaussian():
    x = np.linspace(0, 4, 4001)
    psi = np.exp(-((x - 2) ** 2) / (4 * 0.1**2))[None]
    spectrum = pair.Spectrum.__new__(pair.Spectrum)
    object.__setattr__(spectrum, "x_a", x)
    object.__setattr__(spectrum, "psi", psi)
    q = viewer.quantiles(spectrum, np.ones((1, 1), complex))
    np.testing.assert_allclose(q, 2 + 0.1 * viewer.SCORES, atol=1e-3)


def test_packing_keeps_sign_and_scale():
    values = np.array([[0.03, -0.05], [0.0, 0.01]])
    back = _values(viewer._pack(values, np.int16), "<i2")
    np.testing.assert_allclose(back, values.ravel(), atol=1e-6)
    assert not _values(viewer._pack(np.zeros(3), np.int8), "i1").any()


def test_published_page_uses_current_template(page):
    text, data = page
    template = files("cf.viewer").joinpath("page.html").read_text("utf-8")
    before, after = template.split(viewer.MARK)
    assert text.startswith(before) and text.endswith(after)
    assert not re.search(r"""(?:src|href)=["']?(?:https?:)?//""", text)
    assert viewer.render(data) == text


def test_published_numbers_match_archive(page, archive):
    _, data = page
    seen = set()
    for path in data["paths"]:
        count = path["frames"], len(data["scores"])
        shift = _values(path["shift"], "i1").reshape(4, *count)
        assert path["shift"]["scale"] < 0.001 and not shift[:, 0].any()
        for run, moved in zip(path["runs"], shift, strict=True):
            row = archive[path["name"], run["phase"]]
            seen.add((path["name"], run["phase"]))
            assert run["work_ev"] == float(row["positive_work_ev"])
            for field in ("duration_fs", "log10_rate_s", "log10_gain"):
                assert run[field] == float(row[field])
            # Separation must increase with probability at every recorded time.
            assert (np.diff(np.array(path["rest_a"]) + moved, axis=1) > 0).all()
            assert 0 < run["closest_a"] <= path["rest_a"][0] < path["mean_a"]
    assert seen == archive.keys() and len(seen) == 156
    assert data["meshes"] == [6]


def test_published_trajectory_can_be_recalculated(page, archive):
    surfaces = refined_replay.surfaces(REFINED)
    name, record = next((n, r) for n, m, g, r in surfaces if m == 6 and g == "finest")
    rows = {phase: row for (path, phase), row in archive.items() if path == name}
    fresh = viewer.path_record((name, record, rows))
    saved = next(p for p in page[1]["paths"] if p["name"] == name)
    np.testing.assert_allclose(fresh["rest_a"], saved["rest_a"], atol=2e-6)
    for key, dtype in (("shift", "i1"), ("mean", "<i2"), ("force", "<i2")):
        a, b = (_values(p[key], dtype) for p in (fresh, saved))
        np.testing.assert_allclose(a, b, atol=1.01 * saved[key]["scale"])
    # The stored cloud and the independently recorded mean move together.
    spectrum, _, _ = nonlinear.spectrum(inner.Surface(record))
    assert abs(fresh["mean_a"] - np.interp(0, viewer.SCORES, fresh["rest_a"])) < 0.02
    assert spectrum.energies_ev[1] - spectrum.energies_ev[0] == pytest.approx(
        fresh["gap_mev"] / 1000
    )


def test_disagreement_with_archive_stops_the_build(archive):
    surfaces = refined_replay.surfaces(REFINED)
    name, record = next((n, r) for n, m, g, r in surfaces if m == 6 and g == "finest")
    rows = {p: dict(row) for (path, p), row in archive.items() if path == name}
    rows[0.0]["positive_work_ev"] = str(1.001 * float(rows[0.0]["positive_work_ev"]))
    with pytest.raises(ArithmeticError, match="positive_work_ev"):
        viewer.path_record((name, record, rows))
