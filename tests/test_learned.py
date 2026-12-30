"""The learned search loop, its scoring rules and its resume behavior.

Most tests replace the learner with a small script that speaks the same command
line. One test runs the real binary when CF_KAMOTSU or PATH provides it.
"""

import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from cf import dynamics
from cf.learned import check, cli, makoto, proposers, report, score, search, space, store

FAKE = r'''#!{python}
"""Stand-in for `kamotsu learn`: a separable least-squares line in pure Python."""
import json, sys
from pathlib import Path

args = sys.argv[1:]
value = lambda name: args[args.index(name) + 1]
Path("calls.log").open("a").write(" ".join(args) + "\n")

def fail(message, code=1):
    print(json.dumps({{"kind": "diagnostic", "severity": "error", "message": message}}))
    sys.exit(code)

if "--examples" in args:
    data = json.loads(Path(value("--examples")).read_text())
    rows = data["examples"] if isinstance(data, dict) else data
    exact = value("--architecture") == "polynomial"
    if exact and len(rows) < 12:
        print("thread 'main' panicked at explore.rs", file=sys.stderr)
        sys.exit(101)
    if exact and value("--max-error") == "0":
        fail("The best one found has maximum error 7. To accept that error, rerun with --max-error 7.")
    if exact and not isinstance(rows[0][0][0], str):
        fail("expected quoted integers")
    x = [[int(v) for v in p] for p, _ in rows]
    y = [int(c) for _, c in rows]
    n, mean = len(y), sum(y) / len(y)
    centers = [sum(c) / n for c in zip(*x)]
    slopes = []
    for j, center in enumerate(centers):
        spread = sum((p[j] - center) ** 2 for p in x)
        slopes.append(sum((p[j] - center) * (c - mean) for p, c in zip(x, y)) / spread if spread else 0)
    model = dict(mean=mean, centers=centers, slopes=slopes)
    out = Path(value("--out"))
    out.mkdir()
    (out / "model.json").write_text(json.dumps(model))
    # Like the real learner, the exact one sets nothing aside when it needs every row.
    empirical = {{"training": {{"max_error": "7"}}, "holdout": {{"max_error": "5"}} if len(rows) > 12 else None}}
    trial = {{"validation_before_refit": {{"max_error": 11}} if len(rows) > 12 else None}}
    numeric = {{"validation": {{"max_error": 9}}, "model": {{"selected_trial": 0, "trials": [trial]}}}}
    (out / "learn.json").write_text(json.dumps(numeric | {{"empirical": empirical}}))
    sys.exit()

model = json.loads((Path(value("--package")) / "model.json").read_text())
predict = lambda p: round(model["mean"] + sum(s * (v - c) for s, v, c in zip(model["slopes"], p, model["centers"])))
if "--evaluate" in args:
    rows = json.loads(Path(value("--inputs")).read_text())
    report = {{"rows": [{{"output": [str(predict(r))]}} for r in rows]}}
else:
    bounds = json.loads(value("--bounds"))
    best = [a if s > 0 else b for (a, b), s in zip(bounds, model["slopes"])]
    report = {{"best": {{"input": [str(v) for v in best], "value": str(predict(best))}}}}
print("not json")
print(json.dumps({{"kind": "learn", "report": report}}))
'''


def smooth(point):
    """A cheap stand-in for cf with an optimum inside the box and one failing corner."""
    u = space.Box.physical().unit([point])[0]
    if u[3] > 0.97:
        return score.Score("failed: test", seconds=0.0)
    target = np.array([0.0, 0.1, 0.0, 0.7, 0.5, 1.0, 0.4])
    gain = -70.0 - 60 * float(np.sum((u - target) ** 2 * np.array([1, 1, 1, 0.5, 0.05, 0.3, 0.2])))
    return score.Score("ok", gain, gain + 1, seconds=0.0)


@pytest.fixture
def binary(tmp_path):
    path = tmp_path / "fake-kamotsu"
    path.write_text(FAKE.format(python=sys.executable), "utf-8")
    path.chmod(0o755)
    return path


def make_store(directory, function=smooth):
    directory.mkdir(parents=True, exist_ok=True)
    return store.Store(directory / "scores.csv", function=function)


# Settings


def test_grid_round_trip_and_bounds():
    box = space.Box.physical()
    for point in box.sobol(20, 3):
        assert space.encode(space.decode(point)) == point
        assert np.all(np.array(box.low) <= point) and np.all(np.array(point) <= box.high)
        assert box.point(box.unit([point])[0]) == point
    assert box.sobol(24, 5) == box.sobol(96, 5)[:24]
    small = box.around(box.low, 0.125)
    assert small.low == box.low
    assert all(a < b <= c for a, b, c in zip(small.low, small.high, box.high, strict=True))
    assert box.around(box.low, 1.0) == box


def test_read_bounds(tmp_path):
    text = '{"distance_a": [2.1, 2.9]}'
    path = tmp_path / "bounds.json"
    path.write_text(text)
    assert space.read_bounds(text) == space.read_bounds(str(path))
    assert space.read_bounds(text).low[0] == 2100
    for bad in ('{"mass": [1, 2]}', '{"coupling": [0.2, 0.1]}', '{"coupling": [0.1]}'):
        with pytest.raises(ValueError):
            space.read_bounds(bad)


# Scores


def test_weak_drive_cannot_win():
    """The gross gain rewards a vanishing drive. The objective does not."""
    base = {"distance_a": 2.3, "quantum_mev": 60, "screening_a": 0.3}
    base |= {"phase_deg": 0, "temperature_k": 300, "detuning": 0.0}
    weak, strong = (score.score(space.encode(base | {"coupling": c})) for c in (0.001, 0.1))
    assert weak.ok and strong.ok
    assert weak.gross_gain > strong.gross_gain - 3
    assert weak.gross_gain - weak.gain > 1.5
    assert strong.gain > weak.gain + 1
    for s in (weak, strong):
        added = 10 ** (s.log10_events - s.log10_passive_events)
        expected = s.gross_gain + math.log10(1 - 1 / added)
        assert s.gain == pytest.approx(expected, abs=1e-6)


def test_steps_are_refined_when_the_drive_is_under_resolved(monkeypatch):
    values = {"distance_a": 2.848, "quantum_mev": 101.6, "screening_a": 0.246}
    values |= {"coupling": 0.239, "phase_deg": 99, "temperature_k": 277, "detuning": -0.219}
    point = space.encode(values)
    result = score.score(point)
    assert result.ok and result.steps_per_cycle > score.CYCLE_STEPS[0]
    stuck = score.score(point, cycle_steps=(40,))
    assert not stuck.ok and stuck.gain is None and "under-resolved" in stuck.status

    def broken(*_, **__):
        raise ArithmeticError("lost contact")

    monkeypatch.setattr(dynamics, "propagate", broken)
    failed = score.score(point)
    assert failed.status == "failed: lost contact" and failed.gain is None


def test_store_saves_each_score_and_repairs_a_torn_line(tmp_path):
    calls = []

    def counted(point):
        calls.append(point)
        return smooth(point)

    points = space.Box.physical().sobol(6, 0)
    first = make_store(tmp_path, counted)(points)
    path = tmp_path / "scores.csv"
    with path.open("a") as stream:
        stream.write("abc,1.6,2")
    again = make_store(tmp_path, counted)
    assert again(points) == first and len(calls) == 6
    text = path.read_text().replace(score.version(), "0" * 12)
    path.write_text(text)
    assert not make_store(tmp_path).scores


# Learner wrapper


def test_wrapper_commands_and_errors(binary, tmp_path):
    tool = makoto.Kamotsu(binary, tmp_path / "work", timeout=30)
    box = space.Box.physical()
    points = box.sobol(16, 1)
    costs = [proposers.to_cost(smooth(p).gain or -99) for p in points]
    with pytest.raises(makoto.LearnError, match="exit 101"):
        tool.fit("polynomial", points[:8], costs[:8])
    exact = tool.fit("polynomial", points, costs)
    assert (exact.max_error, exact.holdout_error) == (7, 5)
    calls = (tmp_path / "work/calls.log").read_text().splitlines()
    assert [c.split("--max-error ")[1].split()[0] for c in calls[-2:]] == ["0", "7"]
    line = tool.fit("affine", points, costs)
    best, cost = tool.minimize(line, box)
    assert tool.predict(line, [best]) == [cost]
    assert cost <= min(tool.predict(line, points))


def test_fit_without_held_out_rows(binary, tmp_path):
    """The learner may report no holdout. The fit is usable, but has no such error."""
    tool = makoto.Kamotsu(binary, tmp_path / "work", timeout=30)
    points = space.Box.physical().sobol(12, 1)
    costs = list(range(12))
    for architecture, worst in (("polynomial", 7), ("affine", 9)):
        fit = tool.fit(architecture, points, costs)
        assert (fit.max_error, fit.holdout_error) == (worst, None)
        assert len(tool.predict(fit, points)) == 12
    learner = proposers.Learner(tool, ("affine", "polynomial"))
    assert learner.fit(points, [-c for c in costs])
    assert [r["holdout_error"] for r in learner.log] == ["none", "none"]
    learner.fit(space.Box.physical().sobol(13, 1), range(13))
    assert [r["holdout_error"] for r in learner.log] == [0.11, 0.05]


def test_files_with_other_columns_are_not_extended(tmp_path):
    path = tmp_path / "rows.csv"
    store.append_rows(path, ("a", "b"), [{"a": 1, "b": 2}])
    store.append_rows(path, ("a", "b"), [{"a": 3, "b": 4}])
    with pytest.raises(ValueError, match="different columns"):
        store.append_rows(path, ("a", "c"), [{"a": 5, "c": 6}])
    assert [r["b"] for r in store.read_rows(path)] == ["2", "4"]


def test_timeout_and_missing_binary(tmp_path, monkeypatch):
    slow = tmp_path / "slow"
    slow.write_text("#!/bin/sh\nsleep 30\n")
    slow.chmod(0o755)
    tool = makoto.Kamotsu(slow, tmp_path / "work", timeout=0.3)
    with pytest.raises(makoto.LearnError, match="timeout"):
        tool.fit("affine", [(1, 2)], [3])
    monkeypatch.delenv("CF_KAMOTSU", raising=False)
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(makoto.LearnError, match="CF_KAMOTSU"):
        makoto.find_binary()
    monkeypatch.setenv("CF_KAMOTSU", str(slow))
    assert makoto.find_binary() == slow.resolve()
    with pytest.raises(makoto.LearnError, match="not an executable"):
        makoto.find_binary(tmp_path / "absent")


def test_architecture_choice_uses_recent_proposal_errors():
    class Tool:
        def fit(self, architecture, points, costs):
            if architecture == "polynomial":
                raise makoto.LearnError("too few rows")
            return makoto.Fit(architecture, None, 100)

    learner = proposers.Learner(Tool())
    learner.fit([(1,), (2,)], [-1.0, -2.0])
    assert learner.chosen == "affine"
    learner.observe({"affine": [-9.0, -9.0], "relu": [-2.0, -9.0]}, [-1.0, None])
    assert learner.errors == {"affine": [8.0], "relu": [1.0], "polynomial": []}
    learner.fit([(1,), (2,)], [-1.0, -2.0])
    assert learner.chosen == "relu"
    assert [r["status"] for r in learner.log] == ["ok", "ok", "too few rows"]


def test_quadratic_recovers_a_quadratic():
    box = space.Box.physical()
    model = proposers.Quadratic(box)
    target = np.full(7, 0.4)

    def exact(points):
        return [-50 - 10 * float(np.sum((u - target) ** 2)) for u in box.unit(points)]

    points = box.sobol(64, 2)
    model.fit(points, exact(points))
    test = box.sobol(20, 9)
    np.testing.assert_allclose(model.predict(test), exact(test), atol=0.01)
    best, gain = model.minimize(box)
    np.testing.assert_allclose(box.unit([best])[0], target, atol=0.02)
    assert gain == pytest.approx(-50, abs=0.01)
    corner = box.around(box.low, 0.125)
    assert model.minimize(corner)[0] == corner.high


# Search methods


@pytest.mark.parametrize("method", search.METHODS)
def test_methods_share_the_budget_rules(method, binary, tmp_path):
    box = space.Box.physical()
    kamotsu = makoto.Kamotsu(binary, tmp_path / "work", timeout=30) if method == "learn" else None

    def run(budget, directory):
        scores = make_store(directory)
        return search.run_method(method, 4, budget, 8, box, scores, directory, kamotsu)

    full = run(24, tmp_path / "full")
    assert len(full.points) == len(set(full.points)) == 24
    assert full.points[:8] == box.sobol(8, 4)
    rows = store.read_rows(tmp_path / "full/trace.csv")
    assert [int(r["evaluation"]) for r in rows] == list(range(1, 25))
    # Only cf results count, and a failure is never the best point.
    gain, best = full.best()
    assert gain == smooth(best).gain == max(s.gain for s in full.scores if s.ok)
    for row in rows:
        expected = smooth(space.encode(row))
        assert row["status"] == expected.status
        assert row["gain"] == ("" if expected.gain is None else str(expected.gain))
        assert (row["source"] == "model") <= (row["predicted"] != "")
    # A run stopped early and extended finishes with the same points.
    run(16, tmp_path / "part")
    assert run(24, tmp_path / "part").points == full.points
    assert store.read_rows(tmp_path / "part/trace.csv") == rows


def test_learn_loop_recovers_from_a_dead_learner(tmp_path):
    dead = tmp_path / "dead"
    dead.write_text("#!/bin/sh\necho broken >&2\nexit 3\n")
    dead.chmod(0o755)
    tool = makoto.Kamotsu(dead, tmp_path / "work", timeout=5)
    box = space.Box.physical()
    run = search.run_method("learn", 0, 12, 8, box, make_store(tmp_path), tmp_path, tool)
    assert len(run.points) == 12
    assert {r["source"] for r in store.read_rows(tmp_path / "trace.csv")} == {"initial", "random"}
    assert {r["status"] for r in store.read_rows(tmp_path / "fits.csv")} == {"exit 3: broken"}


def test_failed_minimizer_is_not_recorded_as_a_repeat(binary, tmp_path):
    class Broken(makoto.Kamotsu):
        def minimize(self, fit, box):
            raise makoto.LearnError("stalled")

    tool = Broken(binary, tmp_path / "work", timeout=30)
    box = space.Box.physical()
    search.run_method("learn", 0, 12, 8, box, make_store(tmp_path), tmp_path, tool)
    rows = store.read_rows(tmp_path / "trace.csv")
    assert [r["source"] for r in rows[8:]] == ["fallback"] * 4


def test_command_line_search_check_and_report(binary, tmp_path, monkeypatch, capsys):
    # One job keeps scoring in this process, where the cheap function is visible.
    original = store.Store

    def cheap(path, **options):
        return original(
            path, **{"others": (), "jobs": 1, "progress": None} | options, function=smooth
        )

    monkeypatch.setattr(cli, "Store", cheap)
    monkeypatch.setattr(check, "score", lambda point, **_: smooth(point))
    out = tmp_path / "run"
    common = ["--kamotsu", str(binary), "--out", str(out)]
    base = ["search", "--methods", "all", "--initial", "8", *common]
    cli.main([*base, "--seeds", "0", "1", "--budget", "16"])
    before = (out / "seed-0/trace.csv").read_text()
    cli.main([*base, "--seeds", "0", "1", "--budget", "16"])
    assert (out / "seed-0/trace.csv").read_text() == before
    cli.main(["check", "--rows", "8", "16", *common])
    results = tmp_path / "results"
    cli.main(["report", "--out", str(out), "--results", str(results)])
    with (results / "summary.csv").open() as stream:
        summary = {r["method"]: r for r in csv.DictReader(stream)}
    assert set(summary) == set(search.METHODS)
    assert all(r["evaluations"] == "16" and r["seeds"] == "2" for r in summary.values())
    assert (results / "progress.png").stat().st_size > 10_000
    held_out = store.read_rows(results / "heldout.csv")
    assert {r["model"] for r in held_out} >= {"mean", "quadratic", "learn affine"}
    assert any(r["status"].startswith("exit 101") for r in held_out)
    # The scan holds the best setting and moves one value at a time.
    best = max(store.read_rows(results / "best.csv"), key=lambda r: float(r["gain"]))
    moved = store.read_rows(results / "scan.csv")
    assert {r["varied"] for r in moved} == set(space.NAMES)
    assert all(r[n] == best[n] for r in moved for n in space.NAMES if n != r["varied"])
    # A directory is never continued with different settings.
    with pytest.raises(SystemExit):
        cli.main([*base, "--budget", "16", "--bounds", '{"distance_a": [2.1, 2.9]}'])
    assert "different ['bounds']" in capsys.readouterr().err


def test_seeds_run_in_worker_processes(tmp_path):
    command = [sys.executable, "-m", "cf.learned", "search", "--methods", "boxes", "--jobs", "2"]
    command += ["--seeds", "0", "1", "--initial", "2", "--budget", "3", "--out", str(tmp_path)]
    env = os.environ | {"PYTHONPATH": str(Path(dynamics.__file__).parents[1])}
    done = subprocess.run(command, capture_output=True, text=True, timeout=600, env=env)
    assert done.returncode == 0, done.stderr
    for seed in (0, 1):
        rows = store.read_rows(tmp_path / f"seed-{seed}/trace.csv")
        assert [r["source"] for r in rows] == ["initial", "initial", "random"]


def test_report_ignores_predictions(tmp_path):
    """The best value comes from the cf column even when a prediction is higher."""
    row = dict.fromkeys(search.TRACE, "0") | {"method": "learn", "source": "model"}
    rows = [
        row | {"predicted": "50", "status": "ok", "gain": "-80"},
        row | {"predicted": "60", "status": "failed: x", "gain": ""},
        row | {"predicted": "-90", "status": "ok", "gain": "-75"},
    ]
    np.testing.assert_array_equal(report.progress(rows), [-80, -80, -75])


# The real learner


def test_real_binary(tmp_path):
    try:
        tool = makoto.Kamotsu(makoto.find_binary(), tmp_path / "work", timeout=60)
    except makoto.LearnError as error:
        pytest.skip(str(error))
    box = space.Box.physical()
    points = [p for p in box.sobol(56, 0) if smooth(p).ok]
    costs = [proposers.to_cost(smooth(p).gain) for p in points]
    for architecture in ("affine", "polynomial"):
        fit = tool.fit(architecture, points, costs)
        predicted = tool.predict(fit, points)
        worst = max(abs(a - b) for a, b in zip(predicted, costs, strict=True))
        assert worst == fit.max_error
        best, cost = tool.minimize(fit, box)
        assert tool.predict(fit, [best]) == [cost]
        assert cost < sorted(predicted)[len(predicted) // 4]
    assert fit.max_error <= 2  # the stand-in objective is an exact quadratic
    package = json.loads((fit.package / "learn.json").read_text())
    assert package["formally_established"]["complete"]
    # One round of the whole loop, with the cheap function in place of cf.
    run = search.run_method("learn", 0, 28, 24, box, make_store(tmp_path), tmp_path, tool)
    rows = store.read_rows(tmp_path / "trace.csv")
    assert rows[24]["source"] == "model" and rows[24]["predicted"]
    assert run.best()[0] > max(s.gain for s in run.scores[:24] if s.ok)
    # A small table can leave no rows for the learner's own held-out check.
    points = np.random.default_rng(0).integers(0, 1000, (27, 5))
    u = points / 500 - 1
    costs = np.rint(7000 + 800 * u[:, 0] ** 2 - 500 * u[:, 3] + 150 * np.sin(3 * u[:, 0]))
    fit = tool.fit("polynomial", points, costs)
    holdout = json.loads((fit.package / "learn.json").read_text())["empirical"]["holdout"]
    assert fit.holdout_error == (int(holdout["max_error"]) if holdout else None)
