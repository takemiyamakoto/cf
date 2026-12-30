"""Published limits and independent calculations for the hot D-T power balance.

Comparisons of small SI numbers set abs=0. The default absolute tolerance of
approx is 1e-12, which would accept any reactivity or radiated power here.
"""

import math

import numpy as np
import pytest
from scipy import constants as sc
from scipy.integrate import quad
from scipy.linalg import solve_banded
from scipy.optimize import brentq, minimize_scalar

from cf.energy import hot
from cf.energy.fuels import DT, KEV_J

U = sc.atomic_mass
FUEL = ((0.5, hot.MASS_U["D"], 1), (0.5, hot.MASS_U["T"], 1))


def least_triple_product(gain):
    best = minimize_scalar(
        lambda t: hot.Plasma(t, t).n_tau_for_gain(gain) * t, bounds=(6, 40), method="bounded"
    )
    return best.fun, best.x


def test_published_ignition_and_breakeven_points():
    # Wurzel & Hsu, arXiv:2105.10954, section III A and Table III.
    def surplus(t):
        plasma = hot.Plasma(t, t)
        return plasma.alpha_power / plasma.radiated - 1

    assert brentq(surplus, 2, 10) == pytest.approx(4.3, abs=0.05)
    for gain, product in ((1.0, 4.6e20), (1e12, 2.9e21)):
        value, temperature = least_triple_product(gain)
        assert value == pytest.approx(product, rel=0.03, abs=0)
        assert temperature == pytest.approx(14, abs=0.6)
    coefficient = hot.bremsstrahlung_w_m3(1e-6)[0] / math.sqrt(1e-6)
    assert coefficient == pytest.approx(5.34e-37, rel=5e-3, abs=0)


def test_thermal_balance_matches_the_textbook_formula():
    for t in (6.0, 14.0, 30.0):
        fusion = 0.25 * DT.reactivity_m3_s(t) * DT.release_kev
        alpha = 0.25 * DT.reactivity_m3_s(t) * DT.charged_kev
        x = t / 510.999
        loss = 5.355e-37 / KEV_J * math.sqrt(t)
        loss *= 1 + 0.7936 * x + 1.874 * x**2 + 3 / math.sqrt(2) * x
        expected = 3 * t / (fusion / 2 + alpha - loss)
        assert hot.Plasma(t, t).n_tau_for_gain(2) == pytest.approx(expected, rel=1e-3, abs=0)


def largest_ash_ratio(metal=()):
    """Largest tau_He / tau_E at which an ignited steady state exists."""
    best = 0.0
    for t in np.linspace(10, 40, 16):
        for helium in np.linspace(0.02, 0.35, 34):
            plasma = hot.Plasma(t, t, impurities=(*metal, hot.Impurity("He", helium)))
            n_tau = plasma.n_tau_for_gain(1e15)
            made = plasma.fusion / (DT.release_kev * KEV_J) * n_tau
            best = max(best, helium / made)
    return best


def test_published_helium_and_impurity_limits():
    # Puetterich et al. (2019), section 3.1, for a plasma without other heating.
    assert largest_ash_ratio() == pytest.approx(15.2, rel=0.03)
    xenon = hot.Impurity("Xe", 4.6e-4, lines=True)
    assert largest_ash_ratio((xenon,)) == pytest.approx(5, rel=0.1)
    # Their fit in nuclear charge covers palladium, which has no published curve.
    for element in ("Ti", "Zr", "Pd"):
        z = hot.ELEMENTS[element][0]
        limit = 0.189547 * 5 ** (-0.0918019 - 0.00286554 * z) * 10.2**0.890157
        limit *= z ** (-1.76106 - 0.0320435 * 5)
        metal = hot.Impurity(element, limit, lines=True)
        assert largest_ash_ratio((metal,)) == pytest.approx(5, rel=0.12)


def test_drag_recovers_published_slowing_down_forms():
    def loss(energy, te, mass, charge, log=17.0):
        return hot.energy_loss_kev_m3_s(energy, hot.MASS_U["D"], 1, mass, charge, te, log)

    # Deuterons on cold deuterium cross over at 14.8 A_b T_e / A_i^(2/3).
    electron = hot._ELECTRON_U

    def crossover(e):
        cold = loss(e, 0.01, hot.MASS_U["D"], 1)
        # Remove the small energy that warm electrons return.
        return loss(e, 3.0, electron, 1) / (1 - 4.5 / e) / cold - 1

    assert brentq(crossover, 20, 200) == pytest.approx(14.8 * 2 * 3 / 2 ** (2 / 3), rel=0.03)
    # Spitzer time 0.023 s T_e^1.5 at 1e20 per m^3, with T_e in keV.
    time = 2 * 150 * (1 - 15 / 150) / loss(150.0, 10.0, electron, 1) / 1e20
    assert time == pytest.approx(0.023 * 10**1.5, rel=0.06)


def test_drag_and_thermal_exchange_agree():
    # Average the test-ion loss over a Maxwellian and compare with the closed form.
    te, ti = 8.0, 14.0
    e = np.linspace(1e-3, 40 * ti, 60_001)
    weight = np.sqrt(e) * np.exp(-e / ti)
    rate = hot.energy_loss_kev_m3_s(e, hot.MASS_U["T"], 1, hot._ELECTRON_U, 1, te, 17)
    tritium = hot.Plasma(te, ti, deuterium=0.0)
    average = (rate @ weight) / weight.sum() * KEV_J
    assert tritium.exchange == pytest.approx(average, rel=2e-3, abs=0)
    assert hot.Plasma(9.0, 9.0).exchange == 0
    assert hot.Plasma(9.0, 8.0).exchange < 0


def test_beam_reactivity_limits():
    # A Maxwellian of deuterons must reproduce the thermal reactivity.
    t = 12.0
    e = np.linspace(0.01, 25 * t, 6001)
    weight = np.sqrt(e) * np.exp(-e / t)
    average = (hot.beam_reactivity_m3_s(e, t) @ weight) / weight.sum()
    assert average == pytest.approx(DT.reactivity_m3_s(t), rel=2e-3, abs=0)
    # Cold tritons leave sigma v at the centre-of-mass energy.
    speed = math.sqrt(2 * 150 * KEV_J / (hot.MASS_U["D"] * U))
    cold = DT.cross_section_m2(150 * DT.cm_fraction) * speed
    assert hot.beam_reactivity_m3_s(150.0, 1e-3)[0] == pytest.approx(cold, rel=1e-3, abs=0)
    assert hot.reactivity_m3_s(17.3) == pytest.approx(DT.reactivity_m3_s(17.3), rel=1e-5, abs=0)


def stix_gain(te, energy):
    """Free-electron beam gain with textbook drag on cold tritium, no diffusion."""
    critical = 14.8 * 2.014 * te / 3.016 ** (2 / 3)
    n_time = 6.27e8 * 2.014 * (te * 1e3) ** 1.5 / 17 * 1e6

    def reactions(e):
        v = math.sqrt(2 * e * KEV_J / (hot.MASS_U["D"] * U))
        slow = 2 * e / n_time * (1 + (critical / e) ** 1.5)
        return DT.cross_section_m2(e * DT.cm_fraction) * v / slow

    return DT.release_kev * quad(reactions, 1.5 * te, energy, epsabs=0)[0] / energy


@pytest.mark.parametrize("te", [4.0, 7.0, 10.0])
def test_fixed_temperature_gain_curve_is_recovered(te):
    # The energy electrons return to the beam adds a few percent to the textbook form.
    ratio = hot.beam_gain(te, 0.5, 200.0) / stix_gain(te, 200.0)
    assert 1.0 < ratio < 1.12
    # A dilute beam in the full model, with losses off, has the same gain.
    plasma = hot.Plasma(te, 0.5, 200.0, 1e-6, 0.0, radiation=0.0)
    assert plasma.beam_fusion / plasma.beam_power == pytest.approx(
        hot.beam_gain(te, 0.5, 200.0), rel=1e-5
    )


def fokker_planck_reactions(energy, te, ti, ions, n_tau, cells=2000):
    """Fusion per beam ion with energy diffusion and loss at 1 / n_tau."""
    m = hot.MASS_U["D"] * U
    face = np.linspace(0, math.sqrt(2 * (1.6 * energy + 15 * max(te, ti)) * KEV_J / m), cells + 1)
    v, h = (face[1:] + face[:-1]) / 2, face[1]
    diffusion, drag = np.zeros(cells + 1), np.zeros(cells + 1)
    inner = face[1:-1]
    for n, mass, t in [(1.0, hot._ELECTRON_U, te)] + [(n, mass, ti) for n, mass, _ in ions]:
        x = mass * U * inner**2 / (2 * t * KEV_J)
        psi = [math.erf(math.sqrt(a)) - 2 * math.sqrt(a / math.pi) * math.exp(-a) for a in x]
        nu = 17 * (sc.e**2 / (sc.epsilon_0 * m)) ** 2 / (4 * math.pi * inner**3)
        d = n * np.array(psi) / x * nu * inner**2 / 2
        diffusion[1:-1] += inner**2 * d
        drag[1:-1] += inner**2 * d * m * inner / (t * KEV_J)  # Keeps a Maxwellian fixed.
    down, up = diffusion / h - drag / 2, diffusion / h + drag / 2
    volume = v**2 * h
    matrix = np.zeros((3, cells))
    matrix[0, 1:] = up[1:-1]
    matrix[1] = -down[1:] - up[:-1] - volume / n_tau
    matrix[2, :-1] = down[1:-1]
    source = np.zeros(cells)
    source[int(math.sqrt(2 * energy * KEV_J / m) / h)] = -1
    count = solve_banded((1, 1), matrix, source) * volume
    assert count.sum() == pytest.approx(n_tau, rel=1e-6, abs=0)
    return count @ hot.beam_reactivity_m3_s(m * v**2 / 2 / KEV_J, ti)


@pytest.mark.parametrize(
    "energy, te, ti", [(150, 5, 10), (150, 10, 10), (200, 10, 10), (150, 8, 20)]
)
def test_slowing_down_against_fokker_planck(energy, te, ti):
    ions = ((0.2, hot.MASS_U["D"], 1), (0.8, hot.MASS_U["T"], 1))
    n_tau = 3e19
    full = fokker_planck_reactions(energy, te, ti, ions, n_tau)
    slow = hot.slow_down(energy, hot.MASS_U["D"], 1, te, ti, ions, n_tau_fast=n_tau, fuse=True)
    thermal = (n_tau - slow.n_time) * hot.reactivity_m3_s(ti)
    assert slow.reactions + thermal == pytest.approx(full, rel=0.05, abs=0)


def test_slowing_down_conserves_energy():
    kept = hot.slow_down(150, hot.MASS_U["D"], 1, 10, 15, FUEL)
    assert kept.to_electrons + kept.to_ions == pytest.approx(1, abs=1e-14)
    assert kept.escaped == pytest.approx(0, abs=1e-14)
    # Energy lost with escaping ions must equal stored energy over confinement time.
    leaky = hot.slow_down(150, hot.MASS_U["D"], 1, 10, 15, FUEL, n_tau_fast=2e19)
    assert leaky.escaped == pytest.approx(leaky.stored_kev_s_m3 / 2e19 / 150, rel=1e-3)
    assert 0.2 < leaky.escaped < 0.6
    fine = hot.slow_down(150, hot.MASS_U["D"], 1, 10, 15, FUEL, fuse=True, points=1537)
    coarse = hot.slow_down(150, hot.MASS_U["D"], 1, 10, 15, FUEL, fuse=True)
    assert coarse.reactions == pytest.approx(fine.reactions, rel=1e-4, abs=0)
    assert coarse.n_time == pytest.approx(fine.n_time, rel=1e-4, abs=0)


def test_power_balance_closes():
    plasma = hot.Plasma(
        9.0,
        17.0,
        140.0,
        0.12,
        0.3,
        (hot.Impurity("Ti", 2e-3, lines=True), hot.Impurity("He", 0.02)),
        n_tau_fast=4e19,
    )
    n_tau = 3e19
    heat = plasma.beam_power + sum(plasma.auxiliary(n_tau)) + plasma.alpha_power
    transport = plasma.thermal_kev * KEV_J / n_tau
    assert heat == pytest.approx(plasma.radiated + transport + plasma.beam_loss, rel=1e-13, abs=0)
    needed = plasma.n_tau_for_gain(1.7)
    assert plasma.gain(needed) == pytest.approx(1.7, rel=1e-12)
    charge = plasma.n_d + plasma.n_t + plasma.beam_fraction + 22 * 2e-3 + 2 * 0.02
    assert charge == pytest.approx(1, abs=1e-15)
    z_eff = plasma.n_d + plasma.n_t + plasma.beam_fraction + 22**2 * 2e-3 + 4 * 0.02
    assert plasma.z_eff == pytest.approx(z_eff, rel=1e-14)


@pytest.mark.parametrize("te, fast_ratio", [(7.0, np.inf), (10.0, np.inf), (10.0, 1.0)])
def test_optimum_is_feasible_and_beats_random_search(te, fast_ratio):
    best = hot.optimize(te, limits=hot.Limits(fast_ratio=fast_ratio))
    n_tau = best.n_tau_for_gain()
    assert min(best.auxiliary(n_tau)) > -1e-39
    assert best.n_d >= best.source * n_tau * (1 - 1e-4)
    if np.isfinite(fast_ratio):
        assert best.n_tau_fast <= n_tau * (1 + 1e-4)
    rng = np.random.default_rng(5)
    feasible = 0
    centre = np.array([best.ti_kev, best.beam_kev, best.beam_fraction, best.deuterium])
    for i in range(1500):
        # Broad samples first, then samples near the reported optimum.
        if i % 2:
            ti, energy, fraction, mix = centre * np.exp(0.1 * rng.normal(size=4))
        else:
            ti, energy = np.exp(rng.uniform(np.log([3, 60]), np.log([50, 500])))
            fraction, mix = rng.uniform([0.01, 0.0], [0.6, 0.6])
        if energy < 2.1 * max(te, ti) or not fraction < 0.9 or not mix < 1:
            continue
        # A trial that keeps fast ions longer than allowed would be unfairly good.
        n_fast = n_tau * fast_ratio
        trial = hot.Plasma(te, ti, energy, fraction, mix, n_tau_fast=n_fast)
        need = trial.n_tau_for_gain()
        if not np.isfinite(need) or min(trial.auxiliary(need)) < 0:
            continue
        if trial.n_d < trial.source * need:
            continue
        feasible += 1
        assert need > n_tau * (1 - 2e-3)
    assert feasible > 15


@pytest.mark.parametrize("log", [15.0, 17.0])
def test_free_temperature_search_covers_both_branches(log):
    # Optima with cool ions near 7 keV and hot ions near 10 keV trade places
    # between these logs. A search from one side alone misses the better one.
    best = hot.optimize(None, limits=hot.SAME, coulomb_log=log).loss_rate()
    for te in (7.2, 8.5, 10.5):
        assert best > hot.optimize(te, limits=hot.SAME, coulomb_log=log).loss_rate() * 0.9999


def test_beam_lowers_confinement_only_with_good_fast_ion_confinement():
    least = {
        mode: hot.optimize(None, beam=beam, limits=limits).n_tau_for_gain()
        for mode, (beam, limits) in hot.MODES.items()
    }
    equal, free, shared, ideal = least.values()
    assert ideal < 0.3 * shared < shared < free < equal
    assert 0.8 < shared / free < 0.95
    # Jassby et al., PPPL-1278 (1976) find 2e18 to 8e18 s/m^3 for gain 1 with
    # two counterstreaming beams, which react faster than a beam on a target.
    assert 2e18 < ideal < 8e18


def test_weaker_drag_helps_and_electrons_must_be_hot():
    gains = [hot.beam_gain(10.0, 10.0, coulomb_log=log) for log in (10, 17, 20)]
    assert gains[0] > gains[1] > gains[2] > 1
    assert hot.beam_gain(1.0, 1.0) < 0.3
    assert not np.isfinite(hot.Plasma(2.0, 2.0).n_tau_for_gain())


def test_radiation_tables_exceed_bremsstrahlung():
    for element in hot.CRYSTALS:
        for te in (2.0, 5.0, 10.0, 20.0, 60.0, 100.0):
            lines = hot.Impurity(element, 0.01, lines=True).cooling_w_m3(te)
            bare = hot.Impurity(element, 0.01).cooling_w_m3(te)
            assert lines > 1.2 * bare
            assert hot.Impurity(element, 0.01, bound=10).cooling_w_m3(te) < bare
    ratio = [
        hot.Impurity(e, 0, lines=True).cooling_w_m3(10) / hot.Impurity(e, 0).cooling_w_m3(10)
        for e in hot.CRYSTALS
    ]
    assert ratio == pytest.approx([4.4, 4.6, 6.0], abs=0.15)


def test_crystal_mixtures_fail_with_unlimited_confinement():
    for element, (_, ratio) in hot.CRYSTALS.items():
        for ion in hot.ION_MODELS.values():
            metal = hot.mixed_metal(element, ratio, **ion)
            assert hot.largest_thermal_gain((metal,)).gain(np.inf) < 0.5
    # A separate grid search finds gain 1 at the limit from the constrained search.
    limit = hot.metal_limit("Ti", lines=True)
    assert limit == pytest.approx(0.088, rel=0.02)
    metal = hot.mixed_metal("Ti", limit, lines=True)
    assert hot.largest_thermal_gain((metal,)).gain(np.inf) == pytest.approx(1, rel=0.02)
    assert metal.fraction / hot.Plasma(20, 20, impurities=(metal,)).fuel == pytest.approx(limit)
    assert hot.metal_limit("Ti", 1e19, lines=True) == 0


def test_electricity_accounting():
    # Of 2 units of heat per unit absorbed, 40% becomes electricity, and
    # each absorbed unit costs 2.5 units at the plug.
    one = hot.electricity(1.0)
    assert one["electricity_out"] == pytest.approx(0.8)
    assert one["electricity_in"] == pytest.approx(2.5)
    assert one["ratio"] == pytest.approx(0.32)
    assert hot.electricity(one["gain_to_break_even"])["ratio"] == pytest.approx(1)
    assert one["gain_to_break_even"] == pytest.approx(5.25)


def test_reject_invalid_inputs():
    for state in (
        dict(te_kev=0, ti_kev=5),
        dict(te_kev=5, ti_kev=np.nan),
        dict(te_kev=5, ti_kev=5, beam_fraction=1.0),
        dict(te_kev=5, ti_kev=5, deuterium=1.2),
        dict(te_kev=5, ti_kev=5, n_tau_fast=0),
        dict(te_kev=5, ti_kev=5, impurities=(hot.Impurity("Pd", 0.03),)),
    ):
        with pytest.raises(ValueError):
            hot.Plasma(**state)
    for args in (("Cu", 0.1), ("Ti", -0.1), ("Ti", 0.1, 22), ("He", 0.1, 0, True)):
        with pytest.raises(ValueError):
            hot.Impurity(*args)
    with pytest.raises(ValueError):
        hot.Impurity("Ti", 0.01, lines=True).cooling_w_m3(0.5)
    with pytest.raises(ValueError):
        hot.slow_down(15, hot.MASS_U["D"], 1, 10, 10, FUEL)
    plasma = hot.Plasma(10, 10)
    for call in (plasma.auxiliary, plasma.gain, plasma.loss_rate, hot.electricity):
        with pytest.raises(ValueError):
            call(-1.0)
