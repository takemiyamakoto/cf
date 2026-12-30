"""The plasma search must score states correctly and never report a guess as a result."""

import csv
import math
from pathlib import Path

import numpy as np
import pytest
from cf.learned.makoto import Kamotsu, LearnError, find_binary

from cf.energy import hot
from cf.energy import plasma_search as ps

RESULTS = Path(__file__).resolve().parents[1] / "results/plasma_search"


@pytest.fixture(scope="module")
def optimum():
    return ps.direct()


def settings(plasma):
    return {name: getattr(plasma, name) for name in ps.NAMES}


def random_states(count, seed=0):
    return [ps.state(p) for p in np.random.default_rng(seed).integers(0, ps.GRID + 1, (count, 5))]


def test_grid_ends_are_the_stated_ranges():
    low, high = ps.state([0] * 5), ps.state([ps.GRID] * 5)
    assert list(low.values()) == pytest.approx([3, 3, 60, 0.002, 0.02])
    assert list(high.values()) == pytest.approx([40, 60, 400, 0.45, 0.60])


def test_score_agrees_with_the_direct_search(optimum):
    # The direct search treats the fast-ion time as a separate variable.
    n_tau, shortfall = ps.score(settings(optimum))
    assert n_tau == pytest.approx(optimum.n_tau_for_gain(1.0), rel=1e-4, abs=0)
    assert shortfall < 1e-4


def test_scored_states_really_have_gain_one():
    checked = 0
    for values in random_states(20):
        # Few fast ions and nearly equal fuel leave room for auxiliary heating.
        values |= dict(te_kev=12.0, beam_fraction=values["beam_fraction"] / 20, deuterium=0.45)
        n_tau, shortfall = ps.score(values)
        if math.isfinite(n_tau) and shortfall == 0:
            plasma = hot.Plasma(**values, n_tau_fast=n_tau)
            assert plasma.gain(n_tau) == pytest.approx(1, rel=1e-6)
            assert min(plasma.auxiliary(n_tau)) >= 0
            assert plasma.n_d >= plasma.source * n_tau
            checked += 1
    assert checked >= 5


def test_the_balance_has_one_solution():
    # score() stops at the first crossing above its lower bound.
    for values in random_states(25, seed=1):
        try:
            grid = np.linspace(math.log(1e16), ps._LONGEST, 60)
            excess = [ps._excess(values, y, 1.0) for y in grid]
        except ValueError:
            continue
        crossings = np.count_nonzero(np.diff(np.sign(excess)))
        assert crossings == math.isfinite(ps.score(values)[0])


def test_impossible_states_get_the_worst_cost():
    # Without a beam, hot electrons radiate more than cold ions fuse.
    dark = dict(te_kev=40.0, ti_kev=3.0, beam_kev=100.0, beam_fraction=0.0, deuterium=0.02)
    plasma = hot.Plasma(**dark)
    assert plasma.radiated > plasma.fusion + plasma.alpha_power
    # This beam starts below twice the ion temperature.
    slow = dict(te_kev=10.0, ti_kev=40.0, beam_kev=70.0, beam_fraction=0.1, deuterium=0.3)
    for values in (dark, slow):
        assert ps.score(values) == (math.inf, math.inf)
    assert ps.cost(math.inf, math.inf) == ps.WORST
    assert ps.cost(1e19, 0) == 100
    assert ps.cost(1e19, 0.1) == 140


def test_a_broken_constraint_cannot_be_the_result():
    base = {"method": "random", "seed": 1, "source": "random", "learner_failures": 0}
    rows = [
        base | dict(order=1, n_tau_s_m3=3e19, shortfall=0.0),
        base | dict(order=2, n_tau_s_m3=1e19, shortfall=1e-3),
        base | dict(order=3, n_tau_s_m3=2e19, shortfall=0.0),
    ]
    rows = [r | dict.fromkeys(ps.NAMES, 1.0) for r in rows]
    assert ps.progress(rows, 3).tolist() == [3e19, 3e19, 2e19]
    assert ps.summarize([rows], 1e19)[0]["over_direct"] == pytest.approx(2)


class FakeLearner:
    """Proposes the middle of the box for one model type and fails for the other."""

    def fit(self, architecture, points, costs):
        assert len(points) == len(costs) <= ps.NEAREST
        assert max(costs) < ps.WORST
        if architecture == "affine":
            raise LearnError("refused")
        return architecture

    def minimize(self, fit, box):
        return tuple((a + b) // 2 + 1 for a, b in zip(box.low, box.high, strict=True)), -999


@pytest.mark.parametrize("method", ps.METHODS)
def test_methods_share_start_and_budget(method):
    rows = ps.search(method, 3, 41, FakeLearner())
    assert [r["order"] for r in rows] == list(range(1, 42))
    assert len({tuple(r[n] for n in ps.NAMES) for r in rows}) == 41
    first = ps.search("random", 3, ps.INITIAL)
    assert [r["cost"] for r in rows[: ps.INITIAL]] == [r["cost"] for r in first]
    sources = {r["source"] for r in rows[ps.INITIAL :]}
    assert ("model" in sources) == (method != "random")
    # A prediction (-999 here) is never stored. Every row can be scored again.
    for row in rows[ps.INITIAL :]:
        n_tau, shortfall = ps.score({n: row[n] for n in ps.NAMES})
        assert row["cost"] == ps.cost(n_tau, shortfall)
    assert rows[0]["learner_failures"] == (3 if method == "learn" else 0)


def test_learn_needs_a_learner():
    with pytest.raises(ValueError, match="needs a learner"):
        ps.search("learn", 1)
    with pytest.raises(ValueError, match="unknown method"):
        ps.search("guess", 1)


def test_command_line_writes_and_reuses_runs(tmp_path, monkeypatch, optimum):
    monkeypatch.setattr(ps, "direct", lambda: optimum)
    options = ["--methods", "random", "--seeds", "1", "--budget", "35", "--jobs", "1"]
    options += ["--out", str(tmp_path / "out"), "--run", str(tmp_path / "run")]
    ps.main(options)
    saved = tmp_path / "run/random-1.csv"
    stamp, first = saved.stat().st_mtime_ns, (tmp_path / "out/runs.csv").read_text()
    ps.main(options)
    assert saved.stat().st_mtime_ns == stamp
    assert (tmp_path / "out/runs.csv").read_text() == first
    assert (tmp_path / "out/progress.png").stat().st_size > 10_000


def test_published_table_can_be_scored_again(optimum):
    least = optimum.n_tau_for_gain(1.0)
    with (RESULTS / "runs.csv").open(newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["method"] != "direct"]
    assert {r["method"] for r in rows} == set(ps.METHODS)
    assert len({r["scored"] for r in rows}) == 1
    for row in rows:
        n_tau, shortfall = ps.score({n: float(row[n]) for n in ps.NAMES})
        assert n_tau == pytest.approx(float(row["n_tau_s_m3"]), rel=1e-4, abs=0)
        assert shortfall < 1e-4
        assert n_tau > 0.999 * least  # no search beats the direct optimum


def test_real_learner(tmp_path):
    try:
        learner = Kamotsu(find_binary(), tmp_path, timeout=60)
    except LearnError as error:
        pytest.skip(str(error))
    rows = ps.search("learn", 1, ps.INITIAL + 3, learner)
    if rows[0]["learner_failures"] == 2:
        pytest.skip("the learner refused or timed out")
    assert any(r["source"] == "model" for r in rows)
