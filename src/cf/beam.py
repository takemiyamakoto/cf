"""Independent power audit and stopping calculation for the 2025 Pd experiment.

The two routes to a yield deliberately do not share a fitted normalization.
The beam model is separate from the crystal's bound-pair calculation. See
docs/beam.md for measurement boundaries and limitations.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import hypot, isfinite, log, log1p, pi, sqrt
from statistics import mean, stdev

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.constants import Avogadro, elementary_charge
from scipy.integrate import quad
from scipy.optimize import brentq

# Chen et al., Nature 644 (2025), Supplementary Notes 1, 7, 10 and 11.
_VOLTAGE_V = 30_000.0
_CURRENT_A = 0.5e-3
_ENERGY_KEV = _VOLTAGE_V / 1_000
_REFERENCE_RANGE_NM = 180.0
_PD_MASS_U = 106.42
_D_MASS_U = 2.0141
_PURE_PD_M3 = 12.007 * 1e6 / _PD_MASS_U * Avogadro
_HOST_PD_M3 = 4.0 / (68.12e-30)
_D_PER_PD = 0.7
_D_M3 = _HOST_PD_M3 * _D_PER_PD
_Q_N_J = 3.27e6 * elementary_charge
_Q_P_J = 4.03e6 * elementary_charge
_Q_MEAN_J = (_Q_N_J + _Q_P_J) / 2

# Bosch & Hale (1992), Table IV. Coefficients in ascending powers of
# centre-of-mass energy in keV, returning S in keV millibarn.
_S_N = (5.3701e4, 3.3027e2, -1.2706e-1, 2.9327e-5, -2.5151e-9)
_S_P = (5.5576e4, 2.1054e2, -3.2638e-2, 1.4987e-6, 1.8181e-10)


def cross_sections_m2(energy_cm_kev: ArrayLike) -> tuple[NDArray, NDArray]:
    """Bare D–D cross sections in m², neutron channel then proton channel.

    Use only the intersection of both published fit intervals. In particular
    the keV fit cannot describe ground-state deuterons in an ambient crystal.
    """
    e = np.asarray(energy_cm_kev, dtype=float)
    if not np.all(np.isfinite(e) & (e >= 0.5) & (e <= 4900)):
        raise ValueError("D–D fit requires 0.5 to 4900 keV in the centre-of-mass frame")
    scale = 1e-31 * np.exp(-31.3970 / np.sqrt(e)) / e
    return (
        np.asarray(scale * np.polynomial.polynomial.polyval(e, _S_N)),
        np.asarray(scale * np.polynomial.polynomial.polyval(e, _S_P)),
    )


@dataclass(frozen=True)
class Detector:
    """Coaxial disk facing an isotropic point source (Supplementary Note 11)."""

    distance_m: float = 0.12
    radius_m: float = 0.0635
    intrinsic_efficiency: float = 0.54

    def __post_init__(self) -> None:
        if not all(isfinite(x) and x > 0 for x in (self.distance_m, self.radius_m)):
            raise ValueError("detector dimensions must be positive and finite")
        if not 0 < self.intrinsic_efficiency <= 1:
            raise ValueError("intrinsic efficiency must be in (0, 1]")

    @property
    def solid_angle_sr(self) -> float:
        # Rationalized expression for 2 pi (1 - d / hypot(d, r)).
        h = hypot(self.distance_m, self.radius_m)
        return 2 * pi * (self.radius_m / h) ** 2 / (1 + self.distance_m / h)

    @property
    def acceptance(self) -> float:
        """Probability of counting one emitted neutron."""
        return self.intrinsic_efficiency * self.solid_angle_sr / (4 * pi)

    def fusion_rate_s(self, counts_s: float, background_s: float = 0.0) -> float:
        """Infer both branches using Note 11's equal-branch approximation."""
        if not (isfinite(counts_s) and 0 <= background_s <= counts_s):
            raise ValueError("rates must be finite with 0 <= background <= counts")
        return 2 * (counts_s - background_s) / self.acceptance


def _nuclear_cross_section(energy_kev: float, z: int, mass_u: float) -> float:
    """ZBL elastic stopping cross section in eV m² for D on a target atom."""
    if energy_kev == 0:
        return 0.0
    mass_screen = (_D_MASS_U + mass_u) * (1 + z**0.23)
    eps = 32.53 * mass_u * energy_kev / (z * mass_screen)
    if eps <= 30:
        reduced = log1p(1.1383 * eps) / (2 * (eps + 0.01321 * eps**0.21226 + 0.19593 * sqrt(eps)))
    else:
        reduced = log(eps) / (2 * eps)
    return 8.46210e-19 * z * _D_MASS_U * reduced / mass_screen


def _stopping_ev_nm(energy_kev: float, k: float, loaded: bool) -> float:
    """Positive magnitude of electronic + elastic loss per nanometre."""
    host_density = _HOST_PD_M3 if loaded else _PURE_PD_M3
    nuclear = host_density * _nuclear_cross_section(energy_kev, 46, _PD_MASS_U)
    if loaded:
        nuclear += _D_M3 * _nuclear_cross_section(energy_kev, 1, _D_MASS_U)
    return k * sqrt(energy_kev) + 1e-9 * nuclear


# The D-on-D ZBL fit changes expression at epsilon = 30.
_ZBL_SPLIT_KEV = 30 * 4 / 32.53


def _range_nm(k: float, loaded: bool, energy_kev: float) -> float:
    # Integrate in sqrt(E) to regularize the integrable endpoint at E = 0.
    def dx(u: float) -> float:
        return 2_000 * u / _stopping_ev_nm(u * u, k, loaded)

    split = [sqrt(_ZBL_SPLIT_KEV)] if loaded and energy_kev > _ZBL_SPLIT_KEV else []
    return quad(dx, 0, sqrt(energy_kev), points=split, epsrel=1e-9)[0]


@dataclass(frozen=True)
class TransportAudit:
    """Fixed-voltage transport estimate at one assumed ion composition."""

    electronic_k: float
    range_nm: float
    neutron_events_s: float
    proton_events_s: float
    nuclear_loss_fraction: float

    @property
    def fusion_rate_s(self) -> float:
        return self.neutron_events_s + self.proton_events_s

    @property
    def fusion_power_w(self) -> float:
        return self.neutron_events_s * _Q_N_J + self.proton_events_s * _Q_P_J


def transport(*, nuclei_per_charge: int = 1) -> TransportAudit:
    """Check the absolute yield at the published potential and current.

    Compare idealized pure D+, D2+ or D3+ beams at fixed power. For the two
    molecular sensitivity cases, assign equal energy shares at dissociation.
    Calibrate only to the reported pure Pd projected range, never to counts.
    """
    if isinstance(nuclei_per_charge, bool) or nuclei_per_charge not in (1, 2, 3):
        raise ValueError("expected one, two or three D nuclei per unit charge")
    k = brentq(
        lambda a: _range_nm(a, False, _ENERGY_KEV) - _REFERENCE_RANGE_NM,
        1e-3,
        1e3,
    )
    incident_kev = _ENERGY_KEV / nuclei_per_charge
    incident_per_s = _CURRENT_A / elementary_charge * nuclei_per_charge
    stop_range = _range_nm(k, True, incident_kev)

    def channel_rate(index: int) -> float:
        # Use the rare-reaction limit. 1 lab keV equals 0.5 keV in the CM.
        # 1e-6 converts an integral in keV/(eV/nm) to metres.
        def integrand(e: float) -> float:
            cross_section = float(cross_sections_m2(e / 2)[index])
            dx_m_per_kev = 1e-6 / _stopping_ev_nm(e, k, True)
            return _D_M3 * cross_section * dx_m_per_kev

        probability = quad(
            integrand,
            1.0,
            incident_kev,
            epsabs=0,
            epsrel=1e-9,
            points=[_ZBL_SPLIT_KEV],
        )[0]
        return incident_per_s * probability

    def nuclear_fraction(e: float) -> float:
        return 1 - k * sqrt(e) / _stopping_ev_nm(e, k, True)

    elastic_loss = quad(nuclear_fraction, 0, incident_kev, points=[_ZBL_SPLIT_KEV], epsrel=1e-9)[0]
    return TransportAudit(
        k, stop_range, channel_rate(0), channel_rate(1), elastic_loss / incident_kev
    )


def benchmark() -> dict[str, float]:
    """Audit a peak detector count, three matched campaigns and a transport model."""
    detector = Detector()
    counts = 165.0
    events = detector.fusion_rate_s(counts)
    beam = _VOLTAGE_V * _CURRENT_A
    cell = 3.8 * 0.2
    power = events * _Q_MEAN_J
    # Compute ratios directly from the paired plateaux rather than inserting
    # the reported mean. Detector efficiency cancels for a stable geometry.
    pairs = ((135.5, 156.7), (142.9, 159.2), (138.6, 164.3))
    changes = [after / before - 1 for before, after in pairs]
    mean_delta_w = mean(
        detector.fusion_rate_s(after - before) * _Q_MEAN_J for before, after in pairs
    )
    model = transport()
    predicted_counts = model.neutron_events_s * detector.acceptance

    return {
        "counts_s": counts,
        "solid_angle_sr": detector.solid_angle_sr,
        "neutron_acceptance": detector.acceptance,
        "fusion_rate_s": events,
        "fusion_power_w": power,
        "background_subtracted_power_w": detector.fusion_rate_s(counts, 0.21) * _Q_MEAN_J,
        "beam_power_w": beam,
        "cell_power_w": cell,
        "gain": power / beam,
        "beam_cell_gain": power / (beam + cell),
        "gap_factor": beam / power,
        "breakeven_rate_s": beam / _Q_MEAN_J,
        "loading_change_fraction": mean(changes),
        "loading_sem_fraction": stdev(changes) / sqrt(len(changes)),
        "loading_increment_w": mean_delta_w,
        "incremental_gain": mean_delta_w / cell,
        "model_d_density_m3": _D_M3,
        "model_range_nm": model.range_nm,
        "model_nuclear_loss_fraction": model.nuclear_loss_fraction,
        "model_fusion_rate_s": model.fusion_rate_s,
        "model_fusion_power_w": model.fusion_power_w,
        "model_gain": model.fusion_power_w / beam,
        "model_counts_s": predicted_counts,
        "model_to_observed_counts": predicted_counts / counts,
        "model_dimer_gain": transport(nuclei_per_charge=2).fusion_power_w / beam,
        "model_trimer_gain": transport(nuclei_per_charge=3).fusion_power_w / beam,
    }
