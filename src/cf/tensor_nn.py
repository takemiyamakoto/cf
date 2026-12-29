"""Match a first-order, isosinglet NN tensor interaction to deuteron mixing.

The shape follows Schiavilla et al., arXiv:2102.02327, Eqs. (2.7), (A14–15).
The fit to the asymptotic D/S ratio follows Phillips, Rupak and Savage,
arXiv:nucl-th/9908054, p. 6. The empirical value 0.0256(4) comes from
Rodning and Knutson, Phys. Rev. C 41, 898, via Schiavilla et al., Table V.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.integrate import simpson, solve_bvp

from .pionless import INTERACTION


@dataclass(frozen=True)
class TensorCalibration:
    """V_T = strength r² exp[−(cutoff r/2)²] S₁₂ P(T=0), in MeV and fm.

    asymptotic_s is in fm^(-1/2). d_norm is the integrated squared D response
    with the unperturbed S state normalized to one. The unrenormalized energy
    shift second_order_mev diagnoses iteration of the tensor alone.
    """

    cutoff: float
    eta: float
    strength: float
    binding_mev: float
    asymptotic_s: float
    d_norm: float
    second_order_mev: float


@lru_cache(maxsize=32)
def calibrate(cutoff=1.29624, eta=0.0256) -> TensorCalibration:
    """Vary only the tensor regulator (fm⁻¹), keeping the central NN force fixed."""
    if not np.isfinite(cutoff) or cutoff <= 0 or not np.isfinite(eta):
        raise ValueError("expected a positive finite tensor cutoff and finite D/S ratio")
    kinetic = 2 * INTERACTION[0]  # ℏ²/m, for r = |r₁ − r₂|
    depth, exponent = INTERACTION[3], INTERACTION[6] / 2
    radius = max(7 / np.sqrt(exponent), 14 / cutoff)  # both Gaussians ≤ exp(−49)

    def mixing(r):
        # <³D₁|S₁₂|³S₁> = √8. The factor r² cancels in the regularized ODE.
        return np.sqrt(8) * np.exp(-((cutoff * r / 2) ** 2))

    def equations(r, y, k):
        # u = r f and w = r³ g for reduced S and D waves. The solver supplies
        # the singular terms −2 f'/r and −6 g'/r through its matrix S.
        f, df, g, dg = y
        potential = k[0] ** 2 + depth * np.exp(-exponent * r**2) / kinetic
        return np.array([df, potential * f, dg, potential * g + mixing(r) * f / kinetic])

    def boundary(left, right, k):
        # Regular origin, f(0)=1. Match the two decaying tails exp(−x) and
        # exp(−x) p(x) at x = κR, p(x) = 1 + 3/x + 3/x².
        x = k[0] * radius
        correction = (3 / x + 6 / x**2) / (1 + 3 / x + 3 / x**2)
        f, df, g, dg = right
        return np.array(
            [
                left[0] - 1,
                left[1],
                left[3],
                radius * df + (x + 1) * f,
                radius * dg + (x + 3 + correction) * g,
            ]
        )

    grid = np.linspace(0, radius, 301)
    seed = np.zeros((4, len(grid)))
    seed[0] = np.exp(-0.2 * grid**2)
    seed[1] = -0.4 * grid * seed[0]
    solution = solve_bvp(
        equations,
        boundary,
        grid,
        seed,
        p=[0.23],
        S=np.diag([0, -2, 0, -6]),
        tol=1e-9,
        max_nodes=10000,
    )
    k = solution.p[0]
    if not solution.success or not np.isfinite(k) or k <= 0:
        raise RuntimeError(f"deuteron tensor calibration failed: {solution.message}")
    r = np.linspace(0, radius, 4001)
    f, _, g, _ = solution.sol(r)
    u, w = r * f, r**3 * g
    if not (u[-1] > 0 > w[-1]):
        raise RuntimeError("unresolved deuteron S or D tail in tensor calibration")
    x = k * radius
    p = 1 + 3 / x + 3 / x**2
    strength = eta * p * u[-1] / w[-1]
    w *= strength
    # Integrate to the matching surface and add the exact free exterior norms.
    norm = simpson(u**2, x=r) + u[-1] ** 2 / (2 * k)
    tail = (w[-1] / p) ** 2 * (0.5 + 3 / x + 6 / x**2 + 3 / x**3) / k
    d_norm = (simpson(w**2, x=r) + tail) / norm
    shift = strength * simpson(u * mixing(r) * r**2 * w, x=r) / norm
    asymptotic_s = u[-1] * np.exp(x) / np.sqrt(norm)
    if not np.isfinite([strength, asymptotic_s, d_norm, shift]).all():
        raise RuntimeError("nonfinite deuteron tensor calibration")
    return TensorCalibration(
        cutoff=float(cutoff),
        eta=float(eta),
        strength=float(strength),
        binding_mev=float(kinetic * k**2),
        asymptotic_s=float(asymptotic_s),
        d_norm=float(d_norm),
        second_order_mev=float(shift),
    )
