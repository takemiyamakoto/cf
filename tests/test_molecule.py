"""Cross-check the contact solver using an independent electronic potential."""

import json

import numpy as np
import pytest
from scipy.optimize import minimize_scalar

from cf import molecule


def test_united_atom_and_dissociation_limits():
    r = np.array([1e-6, 1e3])
    v = molecule.potential_ev(r * molecule._BOHR_A) / molecule._RY_EV
    assert v[0] - 2 / r[0] == pytest.approx(-3.807448754, abs=1e-7)
    assert v[1] * r[1] ** 6 == pytest.approx(-12.99805341, rel=3e-5)


def test_electronic_fit():
    # Compare the two analytic terms separately at one bohr (Table VII).
    mean, gap = molecule._curves_ry(np.array([1.0]))
    assert mean[0] == pytest.approx(0.2531959, abs=2e-6)
    assert gap[0] == pytest.approx(1.0045507, abs=1e-6)
    minimum = minimize_scalar(molecule.potential_ev, bounds=(0.4, 1), method="bounded")
    assert minimum.x == pytest.approx(0.7415, abs=0.0002)
    assert minimum.fun == pytest.approx(-4.748, abs=0.001)


def test_molecular_rate():
    result = molecule.benchmark()
    json.dumps(result, allow_nan=False)
    assert result["ground_energy_ev"] == pytest.approx(-4.556, abs=0.001)
    assert result["radius_fm"] == pytest.approx(10.58, abs=0.01)
    assert result["log10_point_rate_s"] == pytest.approx(-63.69, abs=0.01)
    assert 0.5 < result["ratio_to_reference"] < 2
    refined = molecule.benchmark(dx_a=0.0005)
    for field in ("ground_energy_ev", "log10_point_rate_s", "log10_matched_convention_rate_s"):
        assert refined[field] == pytest.approx(result[field], abs=1e-6)


@pytest.mark.parametrize("step", [-1, 0.1, np.nan])
def test_bad_mesh(step):
    with pytest.raises(ValueError):
        molecule.benchmark(dx_a=step)
