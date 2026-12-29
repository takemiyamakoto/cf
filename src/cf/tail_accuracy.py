"""Compare isolated variational deuteron tails to the same-force radial solution.

The coordinate is the physical proton-neutron separation r=√2 x, where
x is the mass-scaled internal Jacobi coordinate. This coordinate is distinct from the
four-body matching radius. The comparison uses only the isolated deuteron.
"""

import argparse
from pathlib import Path

import mpmath
import numpy as np
from scipy.optimize import minimize

from . import cluster_ladder as cl
from . import coupled_nn, interior_basis, intrinsic, study

SEPARATIONS = tuple(np.arange(15.0, 46.1, 0.5))
PRODUCTION_ENDPOINTS = (0.455372, 9.258975)


def fit_endpoints():
    """Repeat the two-parameter minimax search for a 12-length geometric grid.

    Compare the largest S,D fractional amplitude error with the binding
    shortfall expressed numerically in keV. This weighting is a choice of
    basis selection criterion. Only the isolated bound state enters it.
    """
    fit = coupled_nn.calibrate()
    r = np.asarray(SEPARATIONS)
    ref = np.array(coupled_nn.waves(fit, r))

    def objective(v):
        if not 0 < v[0] < v[1]:
            return np.inf
        state = intrinsic.deuteron(fit, 12, widths=np.geomspace(*v, 12))
        amplitudes = np.array(intrinsic.radial(state, r))
        return max(np.max(abs(amplitudes / ref - 1)), (state.energy + fit.binding_mev) * 1e3)

    result = minimize(
        objective,
        (0.46, 10.5),
        method="Nelder-Mead",
        options=dict(xatol=1e-6, fatol=1e-6, maxiter=150),
    )
    if not result.success or not np.isfinite(result.fun):
        raise ArithmeticError("deuteron length optimization did not converge")
    return tuple(float(v) for v in np.round(result.x, 6))


def grids():
    """Production lengths plus sensitivity tests independent of crystal gains.

    The production12 endpoints are fixed for cross-platform replay. Use
    fit_endpoints() to repeat their optimization. The shape and geometric16
    comparisons used squared fractional errors at integer separations
    16–46 fm. All these comparisons include the intervals used for selection.
    """
    base = tuple(interior_basis._D[10])
    one = base + cl.EXTRA_D[3:4]
    return {
        "joint10": base,
        "production12": tuple(np.geomspace(*PRODUCTION_ENDPOINTS, 12)),
        "extra11": one,
        "extra12": base + cl.EXTRA_D[3:5],
        "shape11": base + (0.54343,),
        "shape12": base + (0.54372, 22.36843),
        "shape13": one + (0.82576, 4.62053),
        "geometric16": tuple(np.geomspace(0.4, 12.0, 16)),
    }


def _waves(state, low, radii):
    """Evaluate the unit-normalized reduced u,w including coefficient low words."""
    mp = mpmath.mp.clone()
    mp.dps = 50
    r = [mp.mpf(float(x)) for x in radii]
    result = []
    n = len(state.s.coeff)
    for i, part in enumerate((state.s, state.d)):
        ell = 2 * i
        p = ell + mp.mpf("1.5")
        # The Gaussian in physical r is exp(-a*r²/4), a=1/b².
        a = [mp.mpf(float(w)) for w in part.widths[:, 0, 0]]
        c = [
            (mp.mpf(float(high)) + mp.mpf(float(rest))) * mp.sqrt(2 * (w / 2) ** p / mp.gamma(p))
            for w, high, rest in zip(a, part.coeff, low[i * n : (i + 1) * n, 0], strict=True)
        ]
        result.append(
            [
                float(
                    x ** (ell + 1)
                    * mp.fsum(t * mp.exp(-w * x * x / 4) for t, w in zip(c, a, strict=True))
                )
                for x in r
            ]
        )
    return np.array(result)


def compare(name, lengths, radii=SEPARATIONS):
    """Return one record per physical separation and partial wave.

    Amplitudes and their absolute differences are in fm^(-1/2). A signed
    ratio exposes spurious nodes even where the absolute error is small.
    """
    r = np.asarray(radii, dtype=float)
    b = np.asarray(lengths, dtype=float)
    for values in (r, b):
        if values.ndim != 1 or not values.size or not np.all(np.isfinite(values) & (values > 0)):
            raise ValueError("expected positive finite radii and lengths")
    if len(np.unique(b)) != len(b):
        raise ValueError("expected distinct Gaussian lengths")
    fit = coupled_nn.calibrate()
    state = intrinsic.deuteron(fit, len(b), widths=b)
    low = []
    cl._solve(state, *cl._deuteron(fit, state.s.widths[:, 0, 0]), 1, corrections=low)
    energies, coeff = low[0]
    actual = _waves(state, coeff, r)
    reference = np.array(coupled_nn.waves(fit, r))
    if np.any(reference == 0) or not np.all(np.isfinite([actual, reference])):
        raise ArithmeticError("tail is outside the comparison range")
    rows = []
    for i, wave in enumerate(("S", "D")):
        for x, y, ref in zip(r, actual[i], reference[i], strict=True):
            rows.append(
                dict(
                    model=name,
                    nd=len(b),
                    lengths_fm=" ".join(map(str, b.tolist())),
                    energy_mev=state.energy,
                    binding_shortfall_ev=((state.energy + fit.binding_mev) + energies[0]) * 1e6,
                    wave=wave,
                    separation_fm=x,
                    amplitude=y,
                    reference=ref,
                    abs_error=abs(y - ref),
                    ratio=y / ref,
                    relative_error=abs(y / ref - 1),
                    opposite_sign=bool(y * ref < 0),
                )
            )
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="output CSV")
    parser.add_argument(
        "--fit",
        action="store_true",
        help="print independently fitted endpoints before replaying the fixed grids",
    )
    args = parser.parse_args(argv)
    if args.fit:
        print("Fitted Jacobi lengths in fm", *fit_endpoints())
    rows = [r for name, b in grids().items() for r in compare(name, b)]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    study.save_csv(args.out, rows)


if __name__ == "__main__":
    main()
