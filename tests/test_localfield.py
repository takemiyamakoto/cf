"""Controlled spectral and physical checks for periodic intraband screening."""

import json
from itertools import product

import numpy as np
import pytest

from cf.localfield import screen
from cf.pair import _COULOMB

CELL = np.array([[4.1, 0.3, 0.4], [1.3, 4.4, 0.9], [-0.8, -1.5, 3.9]])
FACTOR = 4 * np.pi * _COULOMB


def test_uniform_limit_and_json():
    out = screen(np.full((7, 6, 4), 0.015), CELL)
    length = (FACTOR * 0.015) ** -0.5
    assert out["localfield_a"] == pytest.approx(length, rel=5e-15)
    assert out["uniform_a"] == pytest.approx(length, rel=5e-15)
    assert out["iterations"] == 0
    assert out["residual"] < 1e-14
    assert json.loads(json.dumps(out, allow_nan=False)) == out


@pytest.mark.parametrize(
    "shape,m",
    [
        ((11, 9, 7), (1, -2, 1)),  # all odd and non-orthogonal
        ((8, 9, 10), (4, 1, 2)),  # Nyquist on first axis
        ((9, 8, 10), (2, -1, 5)),  # Nyquist on real FFT axis
        ((8, 10, 12), (4, 5, 6)),  # three simultaneous sign ambiguities
        ((8, 10, 12), (1, 5, 6)),
    ],
)
def test_manufactured_solution(shape, m):
    # Solve A g = 2π m for every ± Nyquist representative independently.
    signs = [(k, -k) if 2 * k == n else (k,) for n, k in zip(shape, m)]
    eig = np.mean(
        [
            np.linalg.norm(np.linalg.solve(CELL, 2 * np.pi * np.array(mode))) ** 2
            for mode in product(*signs)
        ]
    )
    phase = sum(2 * np.pi * freq * idx / n for freq, idx, n in zip(m, np.indices(shape), shape))
    wave = np.cos(phase)
    u0 = 1 / eig
    # For u = u0 + u0/3 cos, -∇²u = cos/3. Solve pointwise for k².
    k2 = (1 - wave / 3) / (u0 * (1 + wave / 3))
    result = screen(k2 / FACTOR, CELL)
    assert result["localfield_a"] ** 2 == pytest.approx(u0, rel=2e-10)
    assert result["residual"] <= 1e-10
    assert result["mode_balance_error"] <= 1e-10
    assert result["ratio_to_uniform"] > 1
    assert result["iterations"] > 0


def test_invariance_scaling_and_zero_regions():
    density = np.zeros((7, 8, 9))
    density[:3, 1:6, ::2] = 0.09
    copy = density.copy()
    out = screen(density, CELL)
    assert out["localfield_a"] > out["uniform_a"]
    rolled = np.roll(density, (2, 3, 5), axis=(0, 1, 2))
    scale = 2.7
    scaled = screen(rolled / scale**2, scale * CELL)
    for key in ("localfield_a", "uniform_a"):
        assert scaled[key] == pytest.approx(out[key] * scale, rel=5e-11)
    # Axis permutations also move the real FFT axis and change cell handedness.
    flipped = screen(density.transpose(2, 1, 0), CELL[::-1])
    assert flipped["localfield_a"] == pytest.approx(out["localfield_a"], rel=5e-11)
    np.testing.assert_array_equal(density, copy)


@pytest.mark.parametrize(
    "bad",
    [
        np.ones((2, 2)),
        np.ones((0, 2, 2)),
        np.zeros((2, 2, 2)),
        [[[-0.01, 0.2]]],
        [[[1j]]],
        [[[np.inf]]],
        [[[np.nan]]],
    ],
)
def test_invalid_field(bad):
    with pytest.raises(ValueError):
        screen(bad, CELL)


@pytest.mark.parametrize(
    "bad", [np.eye(2), np.ones((3, 3)), np.eye(3) * 1j, np.full((3, 3), np.nan)]
)
def test_invalid_lattice(bad):
    with pytest.raises(ValueError):
        screen(np.ones((3, 3, 3)), bad)


def test_unconverged_input_rejected():
    field = np.arange(60).reshape(3, 4, 5) / 100
    with pytest.raises(ArithmeticError, match="converge"):
        screen(field, CELL, maxiter=1)
    for settings in (dict(maxiter=0), dict(rtol=0), dict(rtol=1.5)):
        with pytest.raises(ValueError):
            screen(field, CELL, **settings)
