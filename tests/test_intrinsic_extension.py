"""Nested intrinsic widths, variational spectra and four-body primitive ordering."""

import os
import shutil

import numpy as np
import pytest
from scipy.linalg import eigvalsh
from threadpoolctl import threadpool_limits

from cf import continuum, intrinsic, spinors
from cf import intrinsic_extension as extension


@pytest.fixture(scope="module")
def levels():
    if shutil.which(os.environ.get("CXX", "c++")) is None:
        pytest.skip("C++17 needed for trimer integrals")
    with threadpool_limits(limits=1):
        return [extension.extension(k) for k in range(4)]


def test_original_basis_and_full_spectrum(levels):
    fit, ground, spectra = levels[0]
    with threadpool_limits(limits=1):
        original, ref = spinors.states(7, 5)
        expected = continuum.spectra(original, ref)
    assert fit == original
    for a, b, x, y in zip(ground, ref, spectra, expected, strict=True):
        assert a.energy == pytest.approx(b.energy, abs=1e-10)
        np.testing.assert_allclose(a.vector, b.vector, atol=1e-8, rtol=1e-9)
        np.testing.assert_allclose(x.energies, y.energies, atol=1e-7, rtol=1e-9)


@pytest.mark.parametrize("charge", [0, 1])
def test_nonrectangular_trimer_selection(charge):
    # Select the same 28 pairs from a complete independent 8 x 8 grid.
    x, y = intrinsic.COMPACT_T[5]
    b, c = np.asarray(extension.EXTRA_T).T
    grid = intrinsic._trimer_basis(8, charge, (np.r_[x, b], np.r_[y, c]))
    pairs = [i * 8 + j for i in range(5) for j in range(5)] + [9 * i for i in (5, 6, 7)]
    for k in range(4):
        chosen = (2 * np.array(pairs[: 25 + k])[:, None] + [0, 1]).ravel()
        for v, full in zip(extension._trimer_basis(k, charge), grid, strict=True):
            for key in ("a", "axis", "labels"):
                np.testing.assert_array_equal(getattr(v, key), getattr(full, key)[chosen])


def test_independent_variational_eigenproblem(levels):
    # Use the generalized symmetric solver directly on the largest primitive
    # matrices. Smaller cases come from deleting the corresponding rows.
    fit = levels[-1][0]
    b = np.array(intrinsic.COMPACT_D[7] + extension.EXTRA_D)
    matrices = [intrinsic._deuteron_matrices(fit, b)]
    for charge in range(2):
        s, d = extension._trimer_basis(3, charge)
        matrices.append(intrinsic._trimer_matrices(fit, charge, intrinsic.THREE_BODY, 1, s, d))
    for k, (current, states, spectra) in enumerate(levels):
        assert current == fit
        for i, (state, spec, (norm, ham)) in enumerate(zip(states, spectra, matrices, strict=True)):
            size = 7 + k if i == 0 else 50 + 2 * k
            assert state.rank == len(spec.energies) == 2 * size
            idx = np.r_[np.arange(size), len(norm) // 2 + np.arange(size)]
            n, h = norm[np.ix_(idx, idx)], ham[np.ix_(idx, idx)]
            metric = eigvalsh(n)
            assert metric[0] > intrinsic.TOL * metric[-1]
            independent = eigvalsh(h, n)
            np.testing.assert_allclose(spec.energies, independent, rtol=2e-8, atol=2e-7)
            np.testing.assert_allclose(spec.coeff.T @ n @ spec.coeff, np.eye(2 * size), atol=1e-8)
            assert spec.energies[0] == state.energy
            if k:
                old = levels[k - 1][2][i].energies
                gap = 2 * size - len(old)
                assert state.energy < old[0]
                # Ritz values of a subspace interlace the full spectrum.
                assert np.all(spec.energies[:-gap] <= old + 1e-7)
                assert np.all(old <= spec.energies[gap:] + 1e-7)


@pytest.mark.parametrize("j", [0, 2])
def test_primitive_order_and_closed_thresholds(j, levels):
    prior = []
    for _, ground, spec in levels:
        rows = spinors.channel_rows(j, ground, [0.4, 0.09])
        keys = [(a.tobytes(), label, np.asarray(axes).tobytes()) for a, label, axes, _, _ in rows]
        assert len(set(keys)) == len(keys)
        retained = set(prior)
        assert [key for key in keys if key in retained] == prior
        prior = keys
        counts = tuple(c.rank - 1 for c in ground[:2])
        x, meta = continuum.contraction(j, spec, [0.4, 0.09], counts)
        assert x.shape == (len(keys), len(keys) - 2 * (3 + j))
        assert min(c["threshold_mev"] for c in meta) > -ground[0].energy


def test_bad_extension_arguments():
    for k, jobs in [(-1, 1), (4, 1), (2.1, 1), (1, 0)]:
        with pytest.raises(ValueError):
            extension.extension(k, jobs)
