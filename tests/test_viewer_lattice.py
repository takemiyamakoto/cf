import math

import numpy as np
import pytest

from cf.viewer import lattice

CASES = dict(lattice.cases())


def _springs(c, central=4.0, sideways=0.6):
    """Exact image-resolved springs of a crystal joined only to near neighbors."""
    a, n = c.atoms, len(c.atoms)
    x, cell = a.get_scaled_positions(), a.cell.array
    blocks, onsite = [], np.zeros((n, 3, 3))
    for i in range(n):
        for j in range(n):
            for s in np.ndindex(3, 3, 3):
                s = np.array(s) - 1.0
                v = (x[j] - x[i] + s) @ cell
                d = np.linalg.norm(v)
                if 1e-6 < d < 0.75 * cell[0, 0]:
                    along = np.outer(v, v) / d**2
                    phi = -(central * along + sideways * (np.eye(3) - along)) / d**3
                    blocks.append((i, j, s, phi))
                    onsite[i] -= phi
    return blocks + [(i, i, np.zeros(3), onsite[i]) for i in range(n)]


def _summed(blocks, n):
    k = np.zeros((n, 3, n, 3))
    for i, j, _, phi in blocks:
        k[i, :, j] += phi
    return k.reshape(3 * n, 3 * n)


def _forces(c, k, along=0.0, between=0.0):
    """Response of the spring crystal, with an optional quartic well at each deuteron."""
    result = {}
    for label, moved in lattice.geometries(c):
        u = moved.positions - c.atoms.positions
        f = -(k @ u.ravel()).reshape(u.shape)
        d = u[c.atoms.numbers == 1]
        square = (d**2).sum(axis=1, keepdims=True)
        f[c.atoms.numbers == 1] -= along * d**3 + between * d * (square - d**2)
        result[label] = f
    return result


@pytest.mark.parametrize("name", ["PdD_+0.0000", "TiD2_tet_+0.0000", "TiD2_v2_2_+0.0000"])
def test_springs_are_recovered_from_the_fewest_displacements(name):
    c = CASES[name]
    exact = _springs(c)
    k = _summed(exact, len(c.atoms))
    found, asymmetry = lattice.force_constants(c, _forces(c, k))
    np.testing.assert_allclose(found, k, atol=1e-9)
    assert asymmetry < 1e-9


@pytest.mark.parametrize("name", ["PdD_+0.0000", "YD2_+0.0000"])
def test_vibrations_between_calculated_wave_vectors(name):
    c = CASES[name]
    exact = _springs(c)
    split = lattice.images(c, _summed(exact, len(c.atoms)))
    for q in ([0.0, 0.0, 0.0], [0.25, 0.25, -0.25], [0.31, 0.07, 0.44]):
        a, _ = lattice.modes(c, exact, np.array(q))
        b, _ = lattice.modes(c, split, np.array(q))
        np.testing.assert_allclose(a, b, atol=2e-6)
    # The whole crystal can move freely.
    assert abs(lattice.modes(c, split, np.zeros(3))[0][:3]).max() < 1e-6


def test_spread_matches_a_single_quantum_oscillator():
    # Independent check from the partition sum over oscillator levels.
    mass, energy = 2.014, 0.037
    n = np.arange(400)
    p = np.exp(-n * energy / lattice.KT)
    expected = (n + 0.5) @ p / p.sum() * lattice.H2M / (mass * energy)
    assert lattice.spread(mass, energy) == pytest.approx(math.sqrt(expected), rel=1e-12)


def test_covariance_reduces_to_isolated_oscillators():
    c = CASES["TiD2_+0.0000"]
    n = len(c.atoms)
    springs = [(i, i, np.zeros(3), 5.0 * np.eye(3)) for i in range(n)]
    cov, lowest = lattice.covariance(c, springs, mesh=2)
    energy = np.sqrt(5.0 * lattice.H2M / c.atoms.get_masses())
    expected = [lattice.spread(m, e) ** 2 for m, e in zip(c.atoms.get_masses(), energy)]
    np.testing.assert_allclose(cov, np.diag(np.repeat(expected, 3)), atol=1e-12)
    assert lowest == pytest.approx(energy.min())


def test_palladium_springs_average_over_a_quartic_well():
    # The mean curvature of k r²/2 + a Σx⁴/4 + b Σx²y²/2 over a cloud of width s
    # is k + 3 a s² + 2 b s² along every axis.
    c = CASES["PdD075_+0.0000"]
    spring, a, b = 0.6, 9.0, -4.0
    forces = _forces(c, np.kron(np.eye(len(c.atoms)), spring * np.eye(3)), a, b)
    for width in (0.17, 0.21):
        columns = lattice._columns(c, forces, width)
        for atom in range(4, 7):
            np.testing.assert_allclose(
                columns[atom, :, atom],
                (spring + (3 * a + 2 * b) * width**2) * np.eye(3),
                atol=1e-9,
            )


def test_spread_and_springs_agree_with_each_other():
    c = CASES["PdD_+0.0000"]
    forces = _forces(c, _summed(_springs(c), len(c.atoms)), 9.0, -4.0)
    width = lattice.matched_spread(c, forces)
    k, _ = lattice.force_constants(c, forces, width)
    cov, _ = lattice.covariance(c, lattice.images(c, k), mesh=4)
    assert math.sqrt(np.diag(cov)[12:].mean()) == pytest.approx(width, abs=2e-4)


def test_an_unstable_crystal_has_no_spread():
    c = CASES["PdD_+0.0000"]
    k = _summed(_springs(c), len(c.atoms))
    with pytest.raises(lattice.Unstable, match="no stable deuterium spread"):
        lattice.matched_spread(c, _forces(c, -k))


def test_pair_blur_leaves_out_the_separation():
    c = CASES["PdD_+0.0000"]
    n = len(c.atoms)
    rng = np.random.default_rng(3)
    m = rng.normal(size=(3 * n, 3 * n))
    cov = m @ m.T / 1000
    pair = (4, 5)
    v = c.atoms.positions[5] - c.atoms.positions[4]
    v /= np.linalg.norm(v)
    first, second = lattice.pair_blur(c, pair, cov)
    i, j = slice(12, 15), slice(15, 18)
    shared = v @ (cov[i, i] + cov[i, j] + cov[j, i] + cov[j, j]) @ v / 4
    # Along the pair only the shared motion remains, and it is equal for both.
    for blur in (first, second):
        assert v @ blur @ blur.T @ v == pytest.approx(shared)
    side = np.cross(v, [0, 0, 1])
    side /= np.linalg.norm(side)
    assert side @ first @ first.T @ side == pytest.approx(side @ cov[i, i] @ side)


def test_density_bytes_are_symmetric_and_reversible():
    c = CASES["TiD2_+0.0000"]
    g = np.arange(lattice.GRID) / lattice.GRID
    x, y, z = np.meshgrid(g, g, g, indexing="ij")
    wave = np.cos(4 * np.pi * x) * np.cos(4 * np.pi * y) * np.cos(4 * np.pi * z)
    density = np.exp(wave)
    raw = lattice.density_bytes(c, density).reshape(density.shape)
    assert (raw == raw.transpose(1, 0, 2)).all()
    low, high = np.log(lattice.DENSITY_RANGE)
    np.testing.assert_allclose(low + raw / 255 * (high - low), wave, atol=(high - low) / 500)
