"""Test uncoupled radial propagation from localized sources at the D–D threshold.

For each reduced wave solve (H-E)u=f, u(0)=0, u'(R)=L u(R), with
f=r^(ell+1) exp(-r²/(2 sigma²)). L is the exact outgoing logarithmic
derivative for either product or the decaying zero-energy slope for D–D.
If v is regular at the origin, Green's identity gives

    u(R) = integral(v f) / [kappa (v'(R) - L v(R))].

This remains regular at poles of the Neumann response v/(kappa v').
The squared-amplitude ratio equals the outward current ratio for each
product. There is no outgoing D–D current at threshold. These source
tests isolate radial resolution and do not predict coupled reaction rates.
"""

import argparse
from pathlib import Path

import mpmath
import numpy as np

from . import free_join, paired_basis, study, surface_transport

SOURCES = (1.0, 2.0, 3.0, 5.0)


def lengths_for(radius, *, fixed_count=False):
    """Example nested additions for longer intervals, in fm.

    The fixed-count variant trades two short lengths for outer resolution.
    Both choices are diagnostics for the free and point-Coulomb problem.
    """
    if not np.isfinite(radius) or radius <= 0:
        raise ValueError("expected a positive matching radius")
    base = 1 / np.sqrt(paired_basis.widths())
    n = int(radius >= 34) + int(radius >= 40)
    if fixed_count:
        base = np.delete(base, [1, 4][:n])
    return np.r_[base, (13.5, 27.0)[:n]]


def _regular(mp, channel, radius):
    """Coefficients of the regular Frobenius series in x=r/R."""
    ell, _, b, k2 = channel
    q, e = b * radius, k2 * radius**2
    terms = [mp.one]
    prior = mp.zero
    small = 0
    for n in range(1, 4 * mp.dps + 100):
        c = (q * terms[-1] - e * prior) / (n * (n + 2 * ell + 1))
        prior = terms[-1]
        terms.append(c)
        small = small + 1 if abs(c) * (n + ell + 1) < mp.eps else 0
        if small >= 4:
            return terms
    raise ArithmeticError("regular radial series failed to converge")


def _integral(mp, terms, a, r, sigma):
    """Integrate each series term analytically against the truncated source."""
    z = (r / sigma) ** 2 / 2
    end = mp.exp(-z)
    m = [mp.zero] * len(terms)
    # m[n] = integral_0^1 x^(2a+n) exp(-z x²) dx. Recur downwards
    # so that the nearly coincident endpoint terms are added, never subtracted.
    for n in (len(m) - 1, len(m) - 2):
        p = mp.mpf(2 * a + n + 1) / 2
        m[n] = mp.gammainc(p, 0, z) / (2 * z**p)
    for n in range(len(m) - 3, -1, -1):
        m[n] = (2 * z * m[n + 2] + end) / (2 * a + n + 1)
    return r ** (a + 1) * mp.fdot(terms, m)


def _reference(mp, channel, r, sources):
    ell, kappa, b, k2 = channel
    if k2:
        slope = surface_transport._outgoing(mp, channel, r)
    else:
        # The D–D threshold solution is proportional to sqrt(r) K_1(2 sqrt(b r)).
        x = 2 * mp.sqrt(b * r)
        slope = -mp.sqrt(b / r) * mp.besselk(0, x) / mp.besselk(1, x)
    a = ell + 1
    terms = _regular(mp, channel, r)
    v = mp.fsum(terms)
    dv = mp.fsum((n + a) * t for n, t in enumerate(terms)) / r
    denominator = kappa * (dv - slope * v)
    exact = [_integral(mp, terms, a, r, sigma) / denominator for sigma in sources]
    return kappa * slope, v / denominator, exact


def _sources(mp, widths, a, r, sources):
    """Gaussian test functions integrated against each unnormalized source."""
    p = a + mp.mpf("0.5")
    norms = [mp.sqrt(2 * w**p / mp.gamma(p)) for w in widths]
    for sigma in sources:
        for_source = []
        for w, c in zip(widths, norms, strict=True):
            z = (w + 1 / sigma**2) / 2
            for_source.append(c * mp.gammainc(p, 0, z * r**2) / (2 * z**p))
        yield for_source


def scan(release, radii=range(26, 46), lengths=None, *, sources=SOURCES, digits=40):
    """Compare radial amplitudes in all five channels for one list of lengths.

    Supply (p+t, n+³He) releases in MeV and all lengths in fm. The default
    is the existing 18-width open basis. Channels 0, 1 and 2 correspond to
    D–D, p+t and n+³He. The source errors are fractions. The dimensionless
    scaled_surface_error is |κ L| times the absolute Green function error
    for a unit surface load with the same outgoing boundary.
    """
    if not isinstance(digits, int) or digits < 30:
        raise ValueError("expected at least 30 digits")
    mp = mpmath.mp.clone()
    mp.dps = digits + 25
    release = tuple(release)
    channels = [surface_transport._channels(mp, j, release, 0) for j in (0, 2)]
    radii, sources = tuple(radii), tuple(sources)
    if not radii or not sources or not all(np.isfinite(x) and x > 0 for x in (*radii, *sources)):
        raise ValueError("expected positive radii and source lengths")
    if lengths is None:
        widths = paired_basis.widths()
    else:
        lengths = np.asarray(lengths, float)
        if lengths.ndim != 1 or not np.isfinite(lengths).all() or not np.all(lengths > 0):
            raise ValueError("expected positive Gaussian lengths")
        with np.errstate(over="ignore", divide="ignore", under="ignore"):
            widths = 1 / lengths**2
        if not np.isfinite(widths).all() or np.any(widths <= 0):
            raise ValueError("unrepresentable Gaussian widths")
    if not len(widths) or len(set(widths)) != len(widths):
        raise ValueError("expected distinct Gaussian lengths")
    widths = tuple(mp.mpf(float(w)) for w in widths)
    sources = tuple(mp.mpf(float(s)) for s in sources)
    records = []
    for radius in radii:
        r = mp.mpf(float(radius))
        moments = [
            [
                [x * r ** (n + 1) for n, x in enumerate(free_join._moments(mp, (u + v) * r**2 / 2))]
                for v in widths[: i + 1]
            ]
            for i, u in enumerate(widths)
        ]
        for group in channels:
            ell = group[1][0]
            mass, kinetic, point, edge = free_join._forms(mp, widths, r, ell, moments)
            gram = mp.matrix(mass.tolist())
            mp.cholesky(gram)
            rcond = 1 / (mp.mnorm(gram, mp.inf) * mp.mnorm(mp.inverse(gram), mp.inf))
            if rcond < mp.power(10, 20 - mp.dps):
                raise ArithmeticError("insufficient precision for the radial Gram matrix")
            loads = list(_sources(mp, widths, ell + 1, r, sources))
            for ch, channel in enumerate(group):
                if ell and not ch:
                    continue
                _, kappa, b, k2 = channel
                boundary, surface, exact = _reference(mp, channel, r, sources)
                h = kappa * (kinetic + point * b - mass * k2) - np.outer(edge, edge) * boundary
                # Complex symmetric reciprocity gives all source responses from one solve.
                y = mp.lu_solve(mp.matrix(h.tolist()), mp.matrix(edge.tolist()))
                defect = abs(boundary * (mp.fdot(edge, y) - surface))
                for sigma, load, ref in zip(sources, loads, exact, strict=True):
                    value = mp.fdot(load, y)
                    ratio = value / ref
                    records.append(
                        dict(
                            radius_fm=float(r),
                            opened=len(widths),
                            channel=ch,
                            ell=ell,
                            relative_energy_mev=float(kappa * k2),
                            source_fm=float(sigma),
                            norm_rcond_inf=float(rcond),
                            scaled_surface_error=float(defect),
                            exact_real=float(ref.real),
                            exact_imag=float(ref.imag),
                            gaussian_real=float(value.real),
                            gaussian_imag=float(value.imag),
                            relative_amplitude_error=float(abs(ratio - 1)),
                            relative_squared_error=float(abs(abs(ratio) ** 2 - 1)),
                        )
                    )
    return records


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--release", type=float, nargs=2, required=True, metavar=("QP", "QN"))
    parser.add_argument("--radii", type=float, nargs="+", default=range(26, 46))
    parser.add_argument("--lengths", type=float, nargs="+", help="complete Gaussian lengths in fm")
    parser.add_argument("--digits", type=int, default=40)
    args = parser.parse_args(argv)
    rows = scan(args.release, args.radii, args.lengths, digits=args.digits)
    args.out.parent.mkdir(exist_ok=True, parents=True)
    study.save_csv(args.out, rows)


if __name__ == "__main__":
    main()
