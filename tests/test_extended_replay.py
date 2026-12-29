"""Replay a fresh trajectory against the archived, independently propagated model."""

import csv
import json
from pathlib import Path

import numpy as np
import pytest

from cf import approach, inner, nonlinear
from cf import extended_replay as replay

ROOT = Path(__file__).resolve().parents[1] / "results"
EXAMPLE = ROOT / "resolved/spinors"


def _read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def test_cache_miss_hit_and_new_boundary(monkeypatch, tmp_path, capsys):
    task = next(t for t in approach.datasets() if t[3].name == "TiD2")
    monkeypatch.setattr(approach, "datasets", lambda: [task])
    monkeypatch.setattr(inner, "VARIANTS", ("direct",))
    cache = tmp_path / "cache"
    args = [
        "--source",
        str(ROOT / "inner"),
        "--outer",
        str(ROOT / "nonlinear"),
        "--scattering",
        str(EXAMPLE / "scattering"),
        "--out",
        str(tmp_path / "out"),
        "--cache",
        str(cache),
        "--verify",
    ]
    replay.main(args)
    summary = json.loads(capsys.readouterr().out)
    assert summary["all_rows"]["count"] == 4 and summary["thermal_rows"] == 2
    assert len(list(cache.glob("*.npz"))) == 1
    got = _read(tmp_path / "out/variations.csv")
    assert {r["case"] for r in got} == {
        r["case"] for r in _read(EXAMPLE / "scattering/convergence.csv")
    }
    fields = ("material", "strain", "bond", "mesh", "phase_deg", "case")

    def key(row):
        return tuple(row[k] for k in fields)

    archive = {key(r): r for r in _read(EXAMPLE / "variations.csv")}
    for row in got:
        for name in ("log10_events", "log10_gain", "log10_j0_gain", "log10_j2_gain"):
            assert float(row[name]) == pytest.approx(float(archive[key(row)][name]), abs=1e-5)

    def never(*args, **kwargs):
        raise AssertionError("recomputed on a hit")

    monkeypatch.setattr(replay, "_calculate", never)
    replay.main(args)
    assert _read(tmp_path / "out/variations.csv") == got
    # The Hamiltonian changes without changing the crystal trajectory.
    args[args.index("--scattering") + 1] = str(ROOT / "resolved/nested/scattering")
    replay.main(args)
    assert len(list(cache.glob("*.npz"))) == 1
    prior = _read(tmp_path / "out/driven.csv")
    best = summary["direct"]["best"]
    by_phase = {float(r["phase_deg"]): r for r in prior}
    assert float(by_phase[best["phase_deg"]]["positive_work_ev"]) == best["positive_work_ev"]
    assert max(float(r["log10_gain"]) for r in prior) != summary["direct"]["best"]["log10_gain"]


def test_cache_fingerprint_and_destination(tmp_path):
    mesh = nonlinear.Mesh()
    key = replay._key({"x": 1}, "direct", mesh)
    assert replay._key({"x": 2}, "direct", mesh) != key
    assert replay._key({"x": 1}, "quadratic", mesh) != key
    assert replay._key({"x": 1}, "direct", inner.FINE) != key
    path = tmp_path / "other.npz"
    np.savez(path, key=key)
    with pytest.raises(ValueError, match="fingerprint"):
        replay.Trajectory.load(path, mesh)
    with pytest.raises(ValueError, match="separate"):
        replay.rerun("a", "b", tmp_path, "c", cache=tmp_path)


def test_no_object_arrays(tmp_path):
    path = tmp_path / "bad.npz"
    np.savez(path, key=path.stem, energies_ev=np.array([object()]))
    with pytest.raises(ValueError, match="Object arrays"):
        replay.Trajectory.load(path, nonlinear.Mesh())


def test_density_validation():
    mesh = nonlinear.Mesh(levels=4)
    gap = 0.05
    duration = 10 * 2 * np.pi * replay.dynamics.HBAR / gap
    work = np.tile([duration, 0.1, 0.1, 0.1, 0.0, 0.0], (4, 1))
    rho = np.broadcast_to(np.eye(4, dtype=complex), (4, 4, 4)) * (duration * 1e-15 / 4)
    t = replay.Trajectory(np.arange(4) * gap, np.zeros((3, 4)), 0.0, 0.2, rho, work)
    assert t.validate(mesh) is t
    rho[1, 0, 0] *= -1
    rho[1, 1, 1] *= 3
    with pytest.raises(ValueError, match="integrated density"):
        t.validate(mesh)
