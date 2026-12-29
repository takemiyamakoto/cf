"""Check the conversion of the published unpolarized D–D nuclear input."""

import math

import pytest
from scipy import constants as sc

from cf import chiral, pair


@pytest.mark.parametrize(
    "case, proton, neutron",
    [("lower", 48.9, 49.6), ("central", 50.8, 51.0), ("upper", 52.7, 52.4)],
)
def test_branch_order_and_normalization(case, proton, neutron):
    p, n = chiral.coefficients(case)
    assert p / pair.CONTACT_A3_S == pytest.approx(proton / 110, rel=1e-13)
    assert n / pair.CONTACT_A3_S == pytest.approx(neutron / 110, rel=1e-13)


def test_ratio_to_regular_coulomb_density():
    # Direct finite-energy check with S frozen at its threshold value.
    # Both exp(-x) and 1/expm1(x) are representable at 100 eV.
    energy = 100 * sc.eV
    v = math.sqrt(4 * energy / sc.physical_constants["deuteron mass"][0])
    x = 2 * math.pi * sc.alpha * sc.c / v
    density = x / math.expm1(x)
    for value_kev_b, rate in zip((50.8, 51.0), chiral.coefficients(), strict=True):
        sigma = value_kev_b * 1e3 * sc.eV / energy * math.exp(-x) * 1e-28
        assert rate == pytest.approx(sigma * v / density * 1e30, rel=1e-13)


def test_total_and_envelope():
    central = chiral.coefficients()
    assert central == chiral.coefficients("central")
    assert sum(central) == pytest.approx(1.41951522e8, rel=2e-7)
    assert sum(chiral.coefficients("lower")) < sum(central) < sum(chiral.coefficients("upper"))
    with pytest.raises(ValueError, match="case"):
        chiral.coefficients("500 MeV")
