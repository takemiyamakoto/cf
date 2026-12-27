"""Operator, equilibrium, energy and time-resolution checks on a small basis."""

import math

import numpy as np
import pytest
from scipy.constants import eV, k
from scipy.linalg import expm

from cf import dynamics as d
from cf import pair


@pytest.fixture(scope="module")
def spectrum():
    return pair.solve(2.75, 45, 0.35, levels=6, dx_a=0.004)


def test_bath_detailed_balance():
    energies = np.array([0.02, 0.05, 0.095, 0.15])
    cfg = d.Drive(temperature_k=400)
    transition, _ = d._bath(energies, cfg, 100)
    gibbs = np.exp(-energies * eV / (k * cfg.temperature_k))
    flux = transition * gibbs[None, :]
    assert transition.min() > 0
    np.testing.assert_allclose(transition.sum(axis=0), 1, atol=1e-14, rtol=0)
    np.testing.assert_allclose(flux, flux.T, rtol=1e-12)


def test_kick_against_dense_exponential():
    x = np.array([-0.11, 0.18, -0.24])
    operator = np.diag(x, 1) + np.diag(x, -1)
    for z in (-1, 0, 1):
        np.testing.assert_allclose(d._kick(x, z), expm(1j * z * operator), atol=1e-14, rtol=0)
    with pytest.raises(ValueError):
        d._kick(x, 2)


@pytest.mark.parametrize("temp", [0, 300])
def test_unforced_equilibrium(spectrum, temp):
    trace = d.propagate(spectrum, d.Drive(coupling=0, temperature_k=temp, steps_per_cycle=12))
    expected = pair.thermal_log10_rate(spectrum, temp)
    np.testing.assert_allclose(trace.log10_rates, expected, rtol=0, atol=1e-11)
    np.testing.assert_allclose(trace.log10_diagonal_rates, expected, rtol=0, atol=1e-11)
    np.testing.assert_allclose(trace.rho, np.diag(d.gibbs(spectrum.energies_ev, temp)), atol=1e-13)
    summary = trace.summary()
    assert summary["log10_events"] == pytest.approx(
        expected + math.log10(trace.times_fs[-1] * 1e-15), abs=1e-11
    )
    assert summary["net_work_ev"] == 0
    assert summary["log10_gain"] is None


def test_unitary_limit(spectrum):
    drive = d.Drive(temperature_k=0, relaxation_fs=np.inf, dephasing_fs=np.inf, steps_per_cycle=16)
    trace = d.propagate(spectrum, drive)
    np.testing.assert_allclose(trace.purity, 1, atol=1e-12, rtol=0)
    np.testing.assert_allclose(trace.to_bath_ev, 0, atol=1e-14)
    assert trace.excess_ev[-1] > 0


def test_driven_state_and_cost(spectrum):
    trace = d.propagate(spectrum, d.Drive(phase_deg=180, steps_per_cycle=24))
    np.testing.assert_allclose(trace.rho, trace.rho.conj().T, atol=1e-14)
    assert np.linalg.eigvalsh(trace.rho).min() >= -1e-14
    assert abs(trace.rho.trace() - 1) < 1e-12
    np.testing.assert_allclose(
        trace.excess_ev + trace.to_bath_ev, trace.work_ev, atol=1e-13, rtol=0
    )
    assert trace.positive_work_ev > trace.work_ev[-1] > 0
    stats = trace.summary(efficiency=0.5, overhead_ev=0.001)
    cost = 2 * np.maximum(np.diff(trace.work_ev), 0).sum() + 0.001
    assert stats["input_ev"] == pytest.approx(cost)
    expected = stats["log10_events"] + math.log10(d.FUSION_EV / cost)
    assert stats["log10_gain"] == pytest.approx(expected, abs=1e-11)
    assert expected <= stats["log10_subspace_gain_bound"]
    assert 0 < stats["interference_factor"] <= len(trace.rho)
    with pytest.raises(ValueError):
        trace.summary(efficiency=0)


def test_second_order_convergence(spectrum):
    results = []
    for steps in (12, 24, 48):
        drive = d.Drive(cycles=2, gap=1, ringdown=1, steps_per_cycle=steps)
        stats = d.propagate(spectrum, drive).summary()
        results.append([stats["log10_events"], stats["net_work_ev"]])
    coarse, fine = abs(np.diff(results, axis=0))
    # Midpoint forcing and Strang splitting give ~4x smaller differences.
    np.testing.assert_allclose(fine / coarse, 0.25, rtol=0.15)
