"""Checks on the nucleon Hamiltonian, independent of the reaction calculation."""

import math
import os
import shutil
from itertools import product

import numpy as np
import pytest

from cf import pionless as nn

needs_compiler = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="rebuilding few-nucleon matrix elements requires a C++17 compiler",
)
NO_3BF = (*nn.INTERACTION[:4], 0.0, *nn.INTERACTION[5:])


@pytest.mark.parametrize("n", [2, 3, 4])
def test_center_of_mass_and_permutation_symmetry(n):
    t = nn.jacobi(n)
    np.testing.assert_allclose(t @ t.T, np.eye(n - 1), atol=1e-14)
    np.testing.assert_allclose(t.T @ t, np.eye(n) - 1 / n, atol=1e-14)
    transforms, weights = nn.permutations_and_weights(n)
    assert len(transforms) == math.factorial(n)
    for rot in transforms:
        np.testing.assert_allclose(rot @ rot.T, np.eye(3), atol=1e-14)
    # In the identity permutation the internal states have unit norm.
    np.testing.assert_allclose(np.diag(weights[:, :, 0, 0]) * math.factorial(n), 1.0)
    # A spatially symmetric orbital leaves one allowed spin-isospin state
    # per charge sector. For A=4 the last two states span the T=0 sector.
    projected = weights[:, :, :, 0].sum(axis=2)
    if n == 4:
        projected = projected[-2:, -2:]
    np.testing.assert_allclose(projected @ projected, projected, atol=1e-14)
    assert np.trace(projected) == pytest.approx(2 if n == 3 else 1)


@needs_compiler
def test_deuteron_gaussian_integrals():
    # The deuteron uses x=(r1-r2)/sqrt(2) and only the triplet interaction.
    a = np.array([0.04, 0.45, 1.7])
    overlap, h = nn.matrices(a[:, None, None], [0] * len(a))
    total = a[:, None] + a
    ab = a[:, None] * a
    expected = (2 * np.sqrt(ab) / total) ** 1.5
    energy = 3 * nn.KIN * ab / total - 67.599 * (total / (total + 1.29624**2)) ** 1.5
    np.testing.assert_allclose(overlap, expected, atol=1e-14)
    np.testing.assert_allclose(h, expected * energy, atol=1e-12)


@needs_compiler
def test_spherical_alpha_integrals():
    # The antisymmetric spin-isospin singlet contains three pairs of each
    # kind, one proton pair, and four spin/isospin doublet triples.
    a = 0.61
    overlap, h = nn.matrices([a * np.eye(3)], [5])
    assert overlap[0, 0] == pytest.approx(0.5)
    s, t, d = (cutoff**2 / (2 * a) for cutoff in (1.11479, 1.29624, 1.78885))
    expected = (
        4.5 * a * nn.KIN
        + nn.COULOMB * math.sqrt(2 * a / math.pi)
        - 3 * 31.246 / (1 + s) ** 1.5
        - 3 * 67.599 / (1 + t) ** 1.5
        + 12 * 16.4 / ((1 + d) ** 2 - d**2 / 4) ** 1.5
    )
    assert h[0, 0] / overlap[0, 0] == pytest.approx(expected, abs=1e-11)


@needs_compiler
def test_separated_cluster_norms():
    # At large separation only permutations preserving the partition remain.
    # Equal deuterons also permit exchanging both clusters.
    rot = np.array([[1, -1, 0, 0], [0, 0, 1, -1], [1, 1, -1, -1]]) / np.sqrt([[2.0], [2.0], [4.0]])
    transform = rot @ nn.jacobi(4).T
    split = np.diag([1.0, 1.0, 1e-8])
    overlap, _ = nn.matrices([transform.T @ split @ transform, split, split], [5, 0, 2])
    # Each unprojected three-particle primitive carries intrinsic norm 1/2.
    np.testing.assert_allclose(overlap, np.diag([1 / 3, 0.5 / 4, 0.5 / 4]), atol=1e-8)


@needs_compiler
@pytest.mark.parametrize("n", [3, 4])
def test_reversing_primitive_order(n):
    # The native kernel fills one triangle. Reversing the order exercises
    # the opposite bra and ket for off-diagonal matrix elements.
    rng = np.random.default_rng(318 + n)
    x = rng.normal(size=(18, n - 1, n - 1))
    a = x @ x.transpose(0, 2, 1) + 0.1 * np.eye(n - 1)
    labels = np.arange(len(a)) % len(nn.spin_states(n))
    overlap, h = nn.matrices(a, labels)
    other, reverse = nn.matrices(a[::-1], labels[::-1])
    np.testing.assert_allclose(overlap, other[::-1, ::-1], atol=1e-13, rtol=0)
    np.testing.assert_allclose(h, reverse[::-1, ::-1], atol=1e-11, rtol=0)
    assert np.linalg.eigvalsh(overlap).min() >= -1e-12


@needs_compiler
def test_published_cluster_bindings():
    # Avraham and Bazak, arXiv:2509.11180 Table II. Values are in MeV.
    d = nn.deuteron(10)
    assert -d.energy == pytest.approx(2.213, abs=0.002)
    for force, triton, helion in [(nn.INTERACTION, 8.421, 7.685), (NO_3BF, 9.609, 8.817)]:
        for charged, binding in [(False, triton), (True, helion)]:
            cluster = nn.trinucleon(7, charged, force)
            assert -cluster.energy == pytest.approx(binding, abs=0.002)
            norm, h = nn.matrices(cluster.widths, cluster.labels, force)
            c = cluster.coeff
            assert c @ norm @ c == pytest.approx(1, abs=1e-10)
            assert c @ h @ c == pytest.approx(cluster.energy, abs=1e-9)


@needs_compiler
@pytest.mark.parametrize("force,binding", [(nn.INTERACTION, 28.423), (NO_3BF, 36.778)])
def test_compact_alpha_binding(force, binding):
    # A compact variational space suffices for a ~10 keV control on Table II.
    grid = 1 / np.geomspace(0.55, 4.0, 5) ** 2
    widths = [np.diag(abc) for abc in product(grid, repeat=3)]
    labels = np.repeat([4, 5], len(widths))
    alpha = nn.ground(widths * 2, labels, force)
    assert -alpha.energy == pytest.approx(binding, abs=0.012)
