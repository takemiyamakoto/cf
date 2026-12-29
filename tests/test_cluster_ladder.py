"""Independent tests of the widened cluster calculation and nested state ordering."""

import os
import shutil

import mpmath
import numpy as np
import pytest
from threadpoolctl import threadpool_limits

from cf import cluster_ladder as cl
from cf import continuum, coupled_nn, intrinsic, intrinsic_extension, spinors

NATIVE = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None, reason="C++17 cluster kernels"
)


def test_additional_shapes_retain_old_primitives():
    for charge in (0, 1):
        for k in range(4):
            ref = intrinsic_extension._trimer_basis(k, charge)
            for actual, expected in zip(cl._trimer_basis(k, charge), ref, strict=True):
                for field in ("a", "axis", "labels"):
                    np.testing.assert_array_equal(getattr(actual, field), getattr(expected, field))
    for j in (0, 2):
        keys = []
        for k in range(3, 10):
            shapes = cl.shapes(k)
            assert all(np.all(np.isnan(state.vector)) for state in shapes)
            assert [state.rank for state in shapes] == [
                14 + 2 * min(k, 6),
                100 + 4 * k,
                100 + 4 * k,
            ]
            prior = set(keys)
            rows = spinors.channel_rows(j, shapes, [0.1])
            nxt = [
                (a.tobytes(), label, np.asarray(axes).tobytes()) for a, label, axes, _, _ in rows
            ]
            assert len(set(nxt)) == len(nxt)
            assert [r for r in nxt if r in prior] == keys
            keys = nxt


def test_invalid_grid_or_worker_count():
    for k, jobs in ((-1, 1), (10, 1), (2.1, 1), (6, 0), (5, 1.9)):
        with pytest.raises(ValueError):
            cl.ladder(k, jobs)


def test_deuteron_moments_and_tensor_by_direct_radial_integration():
    # Use synthetic constants to keep the check independent of the fitting BVP.
    from types import SimpleNamespace

    fit = SimpleNamespace(cutoff=1.31, central_cutoff=1.23, central=-42.3, strength=-14.0)
    widths = np.array([1.4, 0.8])
    n, h = cl._deuteron(fit, widths)
    mp = mpmath.mp.clone()
    mp.dps = 50

    def wave(a, ell):
        a = mp.mpf(float(a))
        power = ell + 1
        z = 2 * (a / 2) ** (power + mp.mpf("0.5")) / mp.gamma(power + mp.mpf("0.5"))
        return lambda r: mp.sqrt(z) * r**power * mp.exp(-a * r * r / 4)

    def read(a, i, j):
        return mp.mpf(float(a[0][i, j])) + mp.mpf(float(a[1][i, j]))

    for i, j in [(1, 0), (3, 0), (3, 2)]:
        ell, other = 2 * (i // 2), 2 * (j // 2)
        u = wave(widths[i % 2], ell)
        v = wave(widths[j % 2], other)

        def integrand(r):
            overlap = u(r) * v(r)
            result = mp.zero
            if ell == other:
                result = fit.central * mp.exp(-((r * fit.central_cutoff / 2) ** 2)) * overlap
                result += coupled_nn.KINETIC * (
                    mp.diff(u, r) * mp.diff(v, r) + ell * (ell + 1) * overlap / r**2
                )
            if ell:
                factor = mp.sqrt(8) if not other else -2
                result += (
                    factor * fit.strength * mp.exp(-((r * fit.cutoff / 2) ** 2)) * r * r * overlap
                )
            return result

        expected = mp.quad(integrand, [0, 2, 8, mp.inf])
        assert abs(expected - read(h, i, j)) < mp.mpf("1e-28")
        norm = mp.quad(lambda r: u(r) * v(r), [0, 2, 8, mp.inf]) if ell == other else mp.zero
        assert abs(norm - read(n, i, j)) < mp.mpf("1e-30")


@NATIVE
@pytest.mark.parametrize("charge", [0, 1])
def test_spectator_restriction_against_independent_trimer_kernels(charge):
    # Includes both short and diffuse Jacobi scales and all spin sectors.
    with threadpool_limits(limits=1):
        fit = coupled_nn.calibrate()
        s, d = cl._trimer_basis(9, charge)
        original = intrinsic._trimer_matrices(fit, charge, intrinsic.THREE_BODY, 1, s, d)
        new = cl._trimer(fit, charge, s, d, 1)
    for (a, b), ref in zip(new, original, strict=True):
        assert np.count_nonzero(b) > len(a)
        for piece in (a, b):
            np.testing.assert_array_equal(piece, piece.T)
        np.testing.assert_allclose(a + b, ref, atol=3e-13, rtol=1e-13)


@NATIVE
def test_two_word_eigensystem_skips_no_states():
    with threadpool_limits(limits=1):
        previous = None
        for k in range(3, 10):
            (_, states, spec), low = cl.extended(k)
            for i, (st, s) in enumerate(zip(states, spec, strict=True)):
                assert s.norm_error < 1e-10 and s.residual_mev < 1e-8
                d_energy, d_coeff = low[i]
                for high, correction in ((s.energies, d_energy), (s.coeff, d_coeff)):
                    assert high.shape == correction.shape and np.any(correction)
                    assert np.all(abs(correction) <= abs(np.spacing(high)))
                assert st.rank == len(s.energies) == len(st.vector)
                assert st.energy == s.energies[0] and 0 < st.d_probability < 1
                np.testing.assert_array_equal(st.vector, s.coeff[:, 0])
                assert np.all(np.diff(s.energies) > 0)
                if previous is not None:
                    old = previous[i].energies
                    growth = len(s.energies) - len(old)
                    assert np.all(s.energies[: len(old)] <= old + 1e-9)
                    assert np.all(old <= s.energies[growth:] + 1e-9)
            for j in (0, 2):
                counts = tuple(st.rank - 1 for st in states[:2])
                x, meta = continuum.contraction(j, spec, [0.1], counts)
                assert x.shape[0] - x.shape[1] == 3 + j
                assert min(m["threshold_mev"] for m in meta) > -states[0].energy
            previous = spec


@NATIVE
def test_two_word_correction_resolves_low_parts_of_ill_conditioned_pencil():
    # Eigenvalues are split by an N-low-word effect that ordinary rounding drops.
    mp = mpmath.mp.clone()
    mp.dps = 60
    eps = 2.0**-29
    u = np.array([[1.0, 1.0 - eps], [1.0 - eps, 1.0]])
    v = np.array([[2.0, 2.0 - 4 * eps], [2.0 - 4 * eps, 2.0]])
    low = np.array([[0.0, 2.0**-56], [2.0**-56, 0.0]])
    n = (u, low)
    h = (v, np.zeros_like(v))

    def component():
        return intrinsic.Component(
            np.ones((1, 1, 1)), np.zeros(1, int), np.ones((1, 1)), np.empty(1)
        )

    st = intrinsic.State(np.nan, component(), component(), np.nan, 2, np.nan)
    corrections = []
    s = cl._solve(st, n, h, 1, corrections=corrections)
    # Symmetric and antisymmetric eigenvectors diagonalize both forms.
    expected = [
        (2 + sign * mp.mpf(v[0, 1])) / (1 + sign * (mp.mpf(u[0, 1]) + mp.mpf(low[0, 1])))
        for sign in (1, -1)
    ]
    assert abs((v[0, 0] - v[0, 1]) / (u[0, 0] - u[0, 1]) - float(expected[1])) > 1e-9
    de, dc = corrections[0]
    for j, ref in enumerate(expected):
        got = mp.mpf(float(s.energies[j])) + mp.mpf(float(de[j]))
        assert abs(got - ref) < mp.mpf("1e-20")
        sign = 1 - 2 * j
        offdiag = mp.mpf(float(u[0, 1])) + mp.mpf(float(low[0, 1]))
        scale = 1 / mp.sqrt(2 * (1 + sign * offdiag))
        for i in range(2):
            coeff = mp.mpf(float(s.coeff[i, j])) + mp.mpf(float(dc[i, j]))
            assert abs(abs(coeff) / scale - 1) < mp.mpf("1e-20")
    with pytest.raises(ArithmeticError, match="overlap"):
        cl._solve(st, (np.ones_like(u), low), h, 1)
