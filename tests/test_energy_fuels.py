"""Compare numerical reactivities with the independent Bosch-Hale rate fit.

Every comparison sets abs=0. The default absolute tolerance of approx is
1e-12, which would accept any value on the scale of these quantities in SI.
"""

import math

import numpy as np
import pytest

from cf.energy import fuels

# Bosch & Hale (1992), Table VII. BG, reduced mass energy (keV), C1 to C7.
RATE_FITS = {
    "D-T": [
        (34.3827, 1124656, 1.17302e-9, 1.51361e-2, 7.51886e-2, 4.60643e-3, 1.35e-2)
        + (-1.0675e-4, 1.366e-5)
    ],
    "D-D": [
        (31.3970, 937814, 5.43360e-12, 5.85778e-3, 7.68222e-3, 0, -2.964e-6, 0, 0),
        (31.3970, 937814, 5.65718e-12, 3.41267e-3, 1.99167e-3, 0, 1.0506e-5, 0, 0),
    ],
}


def fitted(name, t):
    total = 0.0
    for bg, mass, c1, c2, c3, c4, c5, c6, c7 in RATE_FITS[name]:
        theta = t / (1 - t * (c2 + t * (c4 + t * c6)) / (1 + t * (c3 + t * (c5 + t * c7))))
        xi = (bg**2 / (4 * theta)) ** (1 / 3)
        total += c1 * theta * math.sqrt(xi / (mass * t**3)) * math.exp(-3 * xi)
    return total * 1e-6


@pytest.mark.parametrize("fuel", [fuels.DT, fuels.DD], ids=lambda f: f.name)
@pytest.mark.parametrize("t", [2.0, 5.0, 10.0, 20.0, 50.0])
def test_reactivity_matches_independent_fit(fuel, t):
    # Integrating the published cross-section fit differs from the separate
    # published rate fit by up to 1.5% here, so this cannot be much tighter.
    assert fuel.reactivity_m3_s(t) == pytest.approx(fitted(fuel.name, t), rel=0.02, abs=0)


def test_cross_section_scale_and_join():
    assert fuels.DT.cross_section_m2(64.0) == pytest.approx(5.03e-28, rel=0.01, abs=0)
    assert fuels.DHE3.cross_section_m2(250.0) == pytest.approx(0.81e-28, rel=0.02, abs=0)
    below, above = fuels.DT.cross_section_m2([550.0, 550.001])
    assert below == pytest.approx(above, rel=0.03, abs=0)


def test_masses_and_domain():
    assert fuels.DD.cm_fraction == 0.5
    assert fuels.DT.cm_fraction == pytest.approx(0.5996, abs=1e-4)
    for bad in (0.1, 1e4, np.nan):
        with pytest.raises(ValueError):
            fuels.DT.cross_section_m2(bad)
    with pytest.raises(ValueError):
        fuels.DT.reactivity_m3_s(0)
