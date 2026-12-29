"""Independent high-precision radial checks of each widened Wick kernel."""

import os
import shutil
from types import SimpleNamespace

import mpmath as mp
import numpy as np
import pytest

from cf import intrinsic, spinors
from cf import pionless as nn
from cf import tensor_basis as tb

pytestmark = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None, reason="integral kernels require C++17"
)
# These stand-in force constants let us check the integrals without fitting the interaction.
FIT = SimpleNamespace(strength=-2.375, central=-61.25, cutoff=1.25, central_cutoff=1.32)
A = np.array([[1.3, 0.25, -0.19], [0.25, 0.7, 0.06], [-0.19, 0.06, 1.2]])
B = np.array([[0.8, 0.09, 0.27], [0.09, 1.4, -0.2], [0.27, -0.2, 0.91]])
U = np.array([0.3, -0.4, 0.9])
V = np.array([-0.35, 0.7, 0.58])
S_KEY, D_KEY = ("c", 0, 0, 4), ("c", 2, 2, 0)
PAIR = 3
TRIPLE = 1


def _matrix(a):
    # The exact binary64 inputs also enter the Python-to-native interface.
    # Decimal strings would change the test under severe cancellation.
    return mp.matrix(np.asarray(a, dtype=float).tolist())


def _reference(angular):
    """Direct determinant ratios and free heat evolution in 70 decimal digits."""
    a, b = _matrix(A), _matrix(B)
    u, v = _matrix(U), _matrix(V)
    axis = _matrix(tb.DIFF[PAIR])
    m = a + b

    def detweight(p):
        return mp.det(p) ** mp.mpf("-1.5")

    def z(left, c, right):
        return (left.T * c * right)[0]

    def gaussian(p):
        angular_factor = z(u, p**-1, v) ** 2 if angular else 1
        return detweight(p) * angular_factor

    def propagated(t):
        # exp(t Laplacian) evolves the ket Gaussian and its harmonic axis.
        # Differentiating this exact integral avoids the native kinetic recurrence.
        heat = mp.eye(3) + 2 * t * b
        inv = heat**-1
        total = a + b * inv
        moment = z(u, total**-1, inv * v) ** 2 if angular else 1
        return detweight(heat) * detweight(total) * moment

    c = m**-1
    q = z(axis, c, axis)
    # The Coulomb substitution leaves a quartic for the D/D matrix element.
    # Integrate its powers directly instead of using a Gaussian quadrature.
    base = z(u, c, v)
    change = z(u, c, axis) * z(axis, c, v) / q
    radial = base**2 - 2 * base * change / 3 + change**2 / 5 if angular else 1
    shift = _matrix(spinors._shifts()[12])
    results = dict(
        norm=gaussian(m),
        four=gaussian(m + shift),
        kinetic=-mp.mpf(nn.KIN) * mp.diff(propagated, mp.mpf(0)),
        singlet=mp.mpf(nn.INTERACTION[2]) * gaussian(m + mp.mpf(nn.INTERACTION[5]) * axis * axis.T),
        triplet=mp.mpf(FIT.central)
        * gaussian(m + mp.mpf(FIT.central_cutoff**2 / 2) * axis * axis.T),
        coulomb=mp.mpf(nn.COULOMB) * detweight(m) * mp.sqrt(2 / (mp.pi * q)) * radial,
        three=mp.mpf(intrinsic.THREE_BODY)
        * sum(gaussian(m + _matrix(s)) for s in spinors._shifts()[3 * TRIPLE : 3 * TRIPLE + 3]),
    )
    if angular:
        # Three quadratic vertices form a single cycle for D/D with a tensor insertion.
        p = m + mp.mpf(FIT.cutoff**2 / 2) * axis * axis.T
        r = p**-1
        strength = mp.mpf(FIT.strength) * detweight(p)
        results["tensor"] = strength * z(u, r, v) * z(v, r, axis) * z(axis, r, u)
        results["sd"] = strength * z(axis, r, u) ** 2
    return {k: float(value) for k, value in results.items()}


def _weights(monkeypatch, terms, cancellation=False):
    """Isolate spatial moments by feeding unit spin weights for the indicated terms."""
    indices = dict(
        kinetic=0,
        singlet=6 * (1 + PAIR),
        triplet=6 * (7 + PAIR),
        coulomb=6 * (13 + PAIR),
        three=6 * (19 + TRIPLE),
        tensor=138 + 22 * PAIR,
    )

    def coefficients(j, keys, reduce):
        # Only the identity permutation is present, except in the two-term
        # cancellation test. All mask bits are on to include every operator.
        w = np.zeros((len(keys), len(keys), 24, 270))
        active = np.zeros(w.shape[:3], np.int32)
        for term in terms:
            w[:, :, 0, indices[term]] = 1.0
        active[:, :, 0] = (1 << 17) - 1
        if cancellation:
            w[:, :, 1, 0] = -1.0
            active[:, :, 1] = 1
        return w, active

    monkeypatch.setattr(spinors, "_coefficients", coefficients)


@pytest.fixture(scope="module", params=[False, True], ids=["SS", "DD"])
def example(request):
    with mp.workdps(70):
        return request.param, _reference(request.param)


@pytest.mark.parametrize("mode", [True, "mixed"])
def test_radial_forms(monkeypatch, example, mode):
    angular, reference = example
    key = D_KEY if angular else S_KEY
    basis = [(B, key, [V] if angular else []), (A, key, [U] if angular else [])]
    for name, expected in reference.items():
        rows = basis
        if name in ("norm", "four", "kinetic"):
            operator = "kinetic"
        elif name == "sd":
            operator = "tensor"
            rows = [(B, S_KEY, []), basis[1]]
        else:
            operator = name
        _weights(monkeypatch, [operator])
        _, values = spinors.elements(rows, 0, FIT, 1, wide=mode)
        value = values[1, 0, {"norm": 0, "four": 2}.get(name, 1)]
        # Wide rounds once on output. Coulomb quadrature still takes the
        # binary64 abscissas and weights. Mixed also rounds covariances,
        # moments and shifted determinants at binary64 precision.
        eps = np.finfo(float).eps
        units = 8 if mode is True else 128
        assert value == pytest.approx(expected, rel=units * eps, abs=0.0), (name, value, expected)


@pytest.mark.parametrize("mode", [True, "mixed"])
def test_near_annihilated_overlap(monkeypatch, mode):
    # Under exchange of particles 1 and 2 the first Jacobi axis reverses.
    # Supply its exact reflection to avoid rotation-roundoff dominating the
    # small norm. The signed difference is below a binary64 ulp of either term.
    t = np.tile(np.eye(3), (24, 1, 1))
    t[1, 0, 0] = -1
    monkeypatch.setattr(nn, "permutations_and_weights", lambda count: (t, None))
    _weights(monkeypatch, ["kinetic"], cancellation=True)
    a = np.diag([1.0, 1.25, 1.5])
    a[0, 1] = a[1, 0] = 2.0**-28
    _, values = spinors.elements([(a, S_KEY, [])], 0, FIT, 1, wide=mode)
    with mp.workdps(70):
        p = _matrix(a)
        r = _matrix(t[1])
        first = mp.det(2 * p) ** mp.mpf("-1.5")
        second = mp.det(p + r * p * r) ** mp.mpf("-1.5")
        assert float(first) == float(second)
        expected = float(first - second)
    # The subtraction loses roughly 56 bits of the two-word significand,
    # leaving about 50 useful bits before the final binary64 transfer.
    assert expected > 0
    assert values[0, 0, 0] == pytest.approx(expected, rel=5e-14, abs=0.0)


@pytest.mark.parametrize("mode", [True, "mixed"])
def test_antisymmetric_overlap(mode):
    """Use all 24 physical permutations with the actual spin–isospin coefficients."""
    rows = [(B, S_KEY, []), (A, S_KEY, [])]
    _, values = spinors.elements(rows, 0, FIT, 1, reduce=False, wide=mode)
    rotations = nn.permutations_and_weights(4)[0].copy()
    rotations[0] = np.eye(3)
    raw = rotations.transpose(0, 2, 1) @ B @ rotations
    weights = spinors._coefficients(0, (S_KEY,), False)[0][0, 0, :, 0]
    with mp.workdps(70):
        terms = []
        for w, b in zip(weights, raw, strict=True):
            # The native determinant reads the upper triangle. BLAS can
            # round the two nominally symmetric halves differently.
            symmetric = np.triu(b) + np.triu(b, 1).T
            terms.append(
                mp.mpf(float(w)) * mp.det(_matrix(A) + _matrix(symmetric)) ** mp.mpf("-1.5")
            )
        expected = float(mp.fsum(terms))
    assert expected != 0
    assert values[1, 0, 0] == pytest.approx(expected, rel=4 * np.finfo(float).eps, abs=0.0)
