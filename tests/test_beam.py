"""Published checks and independent numerical tests for the beam audit."""

import json
from math import pi, sqrt

import numpy as np
import pytest
from scipy.constants import elementary_charge
from scipy.integrate import trapezoid

from cf import beam


def test_note_11_geometry_and_roundoff():
    detector = beam.Detector()
    expected = 2 * pi * (1 - 0.12 / sqrt(0.12**2 + 0.0635**2))
    assert detector.solid_angle_sr == pytest.approx(expected, rel=1e-14)
    assert detector.acceptance == pytest.approx(0.03135308)
    # The paper rounded solid angles and the eV conversion along the way.
    assert detector.fusion_rate_s(165.0) == pytest.approx(10523, rel=3e-4)
    assert detector.fusion_rate_s(0.21, 0.21) == 0
    distant = beam.Detector(distance_m=1e8)
    assert distant.solid_angle_sr == pytest.approx(pi * (0.0635 / 1e8) ** 2, abs=0, rel=1e-13)


def test_note_11_gain_boundary():
    audit = beam.benchmark()
    json.dumps(audit, allow_nan=False)
    assert audit["beam_power_w"] == 15.0
    assert audit["cell_power_w"] == pytest.approx(0.76)
    assert audit["fusion_power_w"] == pytest.approx(6.15e-9, abs=0, rel=1e-3)
    assert audit["gain"] == pytest.approx(4.10e-10, abs=0, rel=1e-3)
    assert audit["beam_cell_gain"] == pytest.approx(audit["fusion_power_w"] / 15.76, abs=0)
    assert audit["gap_factor"] * audit["gain"] == pytest.approx(1)
    assert audit["breakeven_rate_s"] == pytest.approx(2.565e13, rel=1e-4)
    assert audit["background_subtracted_power_w"] < audit["fusion_power_w"]


def test_loading_is_paired_and_not_counted_twice():
    audit = beam.benchmark()
    ratios = np.array([156.7 / 135.5, 159.2 / 142.9, 164.3 / 138.6])
    assert audit["loading_change_fraction"] == pytest.approx(ratios.mean() - 1)
    assert audit["loading_sem_fraction"] == pytest.approx(ratios.std(ddof=1) / sqrt(3))
    # Across the three targets an additional ~21 counts/s cost 0.76 W.
    assert audit["loading_increment_w"] / audit["fusion_power_w"] == pytest.approx(
        (21.2 + 16.3 + 25.7) / (3 * 165)
    )
    assert 1e-9 < audit["incremental_gain"] < 1.1e-9


def test_bosch_hale_mit_formulary_section_9_7():
    neutron, proton = beam.cross_sections_m2([3.0, 5.0, 10.0, 15.0])
    np.testing.assert_allclose(neutron / 1e-31, [2.445e-4, 8.834e-3, 0.2779, 1.178], rtol=5e-4)
    np.testing.assert_allclose(proton / 1e-31, [2.513e-4, 9.038e-3, 0.2812, 1.180], rtol=5e-4)


@pytest.mark.parametrize("value", [-1, 0, 0.4999, 4900.1, np.inf, np.nan])
def test_cross_sections_reject_extrapolation(value):
    with pytest.raises(ValueError):
        beam.cross_sections_m2([15, value])


def test_reject_invalid_inputs():
    for kwargs in ({"radius_m": 0}, {"distance_m": np.inf}, {"intrinsic_efficiency": 1.1}):
        with pytest.raises(ValueError):
            beam.Detector(**kwargs)
    for counts, background in ((10, 11), (15, -1), (np.nan, 1)):
        with pytest.raises(ValueError):
            beam.Detector().fusion_rate_s(counts, background)
    for n in (True, 0, 1.5, 4):
        with pytest.raises(ValueError):
            beam.transport(nuclei_per_charge=n)


def test_transport_with_independent_discretization():
    audit = beam.transport()
    assert beam._range_nm(audit.electronic_k, False, 30.0) == pytest.approx(180)
    assert 170 < audit.range_nm < 180
    assert 0.01 < audit.nuclear_loss_fraction < 0.05
    # Direct integration on a uniform lab energy grid, in eV and nm throughout.
    grid = np.linspace(1_000, 30_000, 10_001)
    stop = np.array([beam._stopping_ev_nm(e / 1_000, audit.electronic_k, True) for e in grid])
    n_d = 0.7 * 4 / 68.12 * 1e30
    flux = 0.5e-3 / elementary_charge
    sigma = beam.cross_sections_m2(grid / 2_000)
    for xs, rate in zip(sigma, (audit.neutron_events_s, audit.proton_events_s), strict=True):
        check = trapezoid(xs / stop, x=grid) * 1e-9 * n_d * flux
        assert rate == pytest.approx(check, rel=1e-6)
        # Full incident cross section over entire path gives a loose ceiling.
        assert rate < n_d * max(xs) * audit.range_nm * 1e-9 * flux


def test_model_mismatch_is_exposed():
    audit = beam.benchmark()
    assert 64 < audit["model_to_observed_counts"] < 66
    assert 0 < audit["model_trimer_gain"] < audit["model_dimer_gain"] < audit["model_gain"] < 1e-7
