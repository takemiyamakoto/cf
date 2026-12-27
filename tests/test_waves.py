"""Checks of Bloch phases, compatible site patterns and geometry bounds."""

import numpy as np
import pytest
from ase import Atoms

from cf import crystals, waves


def test_periodic_self_bond():
    chain = crystals.Crystal("chain", Atoms("H", cell=[2, 8, 8], pbc=True), 50)
    s = crystals.shells(chain, 2.1)[0]
    assert len(s.bonds) == 1
    np.testing.assert_allclose(waves.compatibility(chain, s, [0, 0, 0]), 0)
    np.testing.assert_allclose(waves.compatibility(chain, s, [0.5, 0, 0]), [[-2, 0, 0]], atol=1e-12)
    assert waves.ceiling(chain, s) == pytest.approx(2)
    for q in [[np.nan] * 3, [0] * 4]:
        with pytest.raises(ValueError):
            waves.compatibility(chain, s, q)


@pytest.mark.parametrize("name", list(crystals.catalog()))
def test_returned_wave_reaches_bound(name):
    c = crystals.catalog()[name]
    best, rows = waves.optimize(c, mesh=2)
    assert len(rows) == 8
    assert best["uniform_translation_max_stretch"] == 0
    assert best["all_q_upper_bound"] == pytest.approx(best["max_rms_ratio"])
    u = np.array(best["polarization_real"]) + 1j * np.array(best["polarization_imag"])
    assert np.linalg.norm(u) ** 2 == pytest.approx(c.deuteron_count)
    shell = crystals.shells(c)[0]
    ext = waves.compatibility(c, shell, best["q"]) @ u.ravel()
    assert np.mean(abs(ext) ** 2) ** 0.5 == pytest.approx(best["max_rms_ratio"])
    q = np.array([0.17, -0.42, 0.53])
    B = waves.compatibility(c, shell, q)
    np.testing.assert_allclose(waves.compatibility(c, shell, -q), B.conj())
    np.testing.assert_allclose(waves.compatibility(c, shell, q + [1, 0, -2]), B, atol=1e-12)
    assert (
        np.linalg.norm(B, 2) * (c.deuteron_count / len(B)) ** 0.5
        <= best["all_q_upper_bound"] + 1e-12
    )


def test_grid_validation():
    with pytest.raises(ValueError):
        waves.optimize(crystals.catalog()["PdD"], mesh=0)
