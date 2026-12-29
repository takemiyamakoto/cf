"""Published chiral D–D threshold predictions in the pair solver's normalization.

This benchmark converts the zero-energy results of Viviani et al. (2023)
to the local rate convention. It does not solve the four-body problem.
See docs/chiral.md for provenance and the meaning of the two variations.
"""

import math

from scipy import constants as sc

from .pair import _MU

# Proton first (p + triton), neutron second (n + helion).
# J. Phys. Conf. Ser. 2586, 012076 (2023), p. 3. Energies are in keV.
S0_KEV_B = (50.8, 51.0)
SPREAD_KEV_B = (1.9, 1.4)


def coefficients(case: str = "central") -> tuple[float, float]:
    """Return (A_p, A_n) in Å³/s for an unpolarized pair.

    The lower and upper sensitivity cases move both channels together by
    their quoted spreads. These are envelopes, without a probability model.
    """
    if case not in ("lower", "central", "upper"):
        raise ValueError("case must be lower, central or upper")
    sign = {"lower": -1, "central": 0, "upper": 1}[case]
    # Divide σv by the regular Coulomb density and take v -> 0.
    # 1 keV barn = 1000 eV × 10⁻²⁸ m². Convert m³/s to Å³/s last.
    scale = (1e3 * sc.eV * 1e-28) / (math.pi * sc.alpha * _MU * sc.c * sc.angstrom**3)
    p, n = S0_KEV_B
    dp, dn = SPREAD_KEV_B
    return (p + sign * dp) * scale, (n + sign * dn) * scale
