"""Rebuild the nested four-body study, response archives and convergence diagnostics."""

import argparse
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from scipy.linalg import lapack
from threadpoolctl import threadpool_limits

from . import continuum, coupled, coupled_study, expanded, shifted, signature, spinors, study
from . import four_body as fb

COMPACT = (320, 448, 600, 736, 896, 1056, 1216, 1408, 1600)
FULL = (448, 736, 1056, 1216, 1408, 1600)
FULL_WIDTHS = (3, 4, 5, 6)
TIERS = (0, 1, 3, 6, 9, 15, 21, 27, 31, 35)
WIDTHS = (4, 5, 6, 7, 8, 9, 10)
OPEN = (15, 16, 17, 18, 19, 20)
RADII = (23, 24, 25, 26)
INTERNAL = (4, 5, 6, 7)
ANCHOR = 448


@dataclass(frozen=True)
class Basis:
    compact: int = ANCHOR
    nd: int = 5
    nt: int = 3
    d_excited: int = 9
    trimer_excited: int = 35
    closed_widths: int = 10
    open_widths: int = 15
    split_fm: int = 24

    def dimension(self, j):
        m = self.d_excited
        channels = m * (m + 3) // 2 + (2 + j) * self.trimer_excited
        return (
            (3 + j) * (self.open_widths + 24)
            + (2 + j) * self.compact
            + self.closed_widths * channels
        )


def schedule():
    base = Basis()
    series = {
        "compact": [
            (
                v,
                replace(
                    base, compact=v, nd=7, nt=5, d_excited=13, trimer_excited=99, closed_widths=6
                ),
            )
            for v in FULL
        ],
        "compact_control": [(v, replace(base, compact=v)) for v in COMPACT],
        "excitations": [(v, replace(base, d_excited=min(9, v), trimer_excited=v)) for v in TIERS],
        "closed_widths": [(v, replace(base, closed_widths=v)) for v in WIDTHS],
        "open_widths": [(v, replace(base, open_widths=v)) for v in OPEN],
        "matching_radius": [(v, replace(base, split_fm=v)) for v in RADII],
        "closed_full": [
            (v, replace(base, nd=7, nt=5, d_excited=13, trimer_excited=99, closed_widths=v))
            for v in (*FULL_WIDTHS, 7)
        ],
        "intrinsic": [
            (
                v,
                replace(
                    base,
                    nd=v,
                    nt=v - 2,
                    d_excited=2 * v - 1,
                    trimer_excited=4 * (v - 2) ** 2 - 1,
                    closed_widths=6,
                ),
            )
            for v in INTERNAL
        ],
    }
    cases = {}
    sequence = []
    for label, items in series.items():
        for v, b in items:
            key = "primary" if b.nd == 7 and b.compact == FULL[-1] else f"{label}{v}"
            if b == base:
                key = f"compact_control{ANCHOR}"
            if b == replace(base, closed_widths=6):
                key = "closed_widths6"
            if b.nd == 7 and b.compact == ANCHOR and b.closed_widths == 6:
                key = f"compact{ANCHOR}"
            if cases.setdefault(key, b) != b:
                raise AssertionError("ambiguous series")
            sequence.append(dict(series=label, case=key, size=v))
    return cases, sequence


def sections(p, series):
    """Reorder complete basis blocks to make the requested spaces leading sections."""
    j = p.j
    m = p.num * (3 + j)
    b = m + len(p.tiers)
    if series in ("compact", "compact_control"):
        return p.h, p.n, p.s, [b + (j + 2) * k for k in (FULL if series == "compact" else COMPACT)]
    end = b + ANCHOR * (j + 2)
    r = m + np.arange(len(p.tiers))
    if series == "excitations":
        counts = [np.sum(p.tiers <= i) for i in TIERS]
    elif series in ("closed_widths", "closed_full"):
        counts = [
            np.sum(p.radial < i) for i in (WIDTHS if series == "closed_widths" else FULL_WIDTHS)
        ]
        r = r[np.argsort(p.radial, kind="stable")]
    else:
        raise ValueError("not a prefix series")
    order = np.r_[np.arange(m), np.arange(b, end), r]
    stops = [int(end - b + m + v) for v in counts]
    ix = np.ix_(order, order)
    return p.h[ix], p.n[ix], p.s[:, order], stops


def metric(h, n):
    """Cholesky verifies positive norm in the stored arithmetic, including every prefix."""
    lower, info = lapack.dpotrf(n, lower=1, clean=False)
    if info:
        raise ArithmeticError(f"nonpositive overlap pivot {info}")
    rcond, info = lapack.dpocon(lower, np.linalg.norm(n, 1), uplo="L")
    if info or not rcond > 0:
        raise ArithmeticError("norm condition estimate failed")
    _, info = lapack.dpotrf(h + 35 * n, lower=1, clean=False)
    if info:
        raise ArithmeticError(f"investigate a level below -35 MeV relative to dd at pivot {info}")
    return dict(dimension=len(n), norm_rcond=rcond, lower_bound_mev=-35.0)


def write(out, solutions, metrics, checks, spectra):
    """Only paired, successful solutions enter the inventory."""
    cases, sequence = schedule()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    convergence = []
    diagnostics = []
    for key, b in cases.items():
        row = dict(case=key, **asdict(b))
        pair = []
        partial = []
        for j in (0, 2):
            bd, diag = solutions[key, j]
            if bd.J != j or diag["dimension"] != b.dimension(j):
                raise ValueError(f"wrong sector or basis for {key}")
            diagnostics.append(dict(case=key, J=j, **diag))
            a, r = fb.threshold(bd)
            partial.extend((2 * j + 1) * r)
            row.update(
                {
                    f"j{j}_rank": diag["dimension"],
                    f"j{j}_real_a_fm": a.real,
                    f"j{j}_imag_a_fm": a.imag,
                }
            )
            pair.append(bd)
        row.update(qp_mev=pair[0].release[0], qn_mev=pair[0].release[1])
        row.update(
            {label + "_kev_b": v for label, v in zip(coupled_study.LABELS, partial, strict=True)}
        )
        row.update(sp_kev_b=sum(partial[::2]), sn_kev_b=sum(partial[1::2]))
        convergence.append(row)
        coupled.save(out / (key + ".npz"), pair)
    if len(checks) != 8 or any(not x["derivative_error"] < 1.0e-7 for x in checks):
        raise ArithmeticError("independent endpoint checks failed")
    for name, rows in (
        ("convergence", convergence),
        ("sequence", sequence),
        ("diagnostics", diagnostics),
        ("metric", metrics),
        ("endpoints", checks),
        ("clusters", spectra),
    ):
        study.save_csv(out / (name + ".csv"), rows)


def catalog(nd, spectra):
    return [
        dict(
            nd=nd,
            nt=nd - 2,
            cluster=name,
            state=k,
            energy_mev=en,
            norm_error=spec.norm_error,
            residual_mev=spec.residual_mev,
        )
        for name, spec in zip(("d", "t", "h"), spectra, strict=True)
        for k, en in enumerate(spec.energies)
    ]


def generate(out, jobs):
    if jobs < 1:
        raise ValueError("jobs must be positive")
    cases, seq = schedule()
    solutions = {}
    checks = []
    metrics = []
    spectra = []
    sensitivity = []
    for nd in (5, 4, 6, 7):
        fit, clusters = spinors.states(nd, nd - 2, jobs)
        spec = continuum.spectra(fit, clusters, jobs)
        spectra.extend(catalog(nd, spec))
        for j in (0, 2):
            base = expanded.build(
                j,
                fit,
                clusters,
                spec,
                COMPACT[-1] if nd in (5, 7) else ANCHOR,
                jobs,
                radii=expanded.RADII[: {4: 6, 5: 10, 6: 6, 7: 7}[nd]],
            )
            p = expanded.direct_match(j, *base, split=24)
            if nd == 7:
                # A seventh width is a separate test at the 448-function anchor.
                extra = subset(p, ANCHOR, 7)
                key = "closed_full7"
                solutions[key, j] = single(key, extra, jobs, metrics)
                del extra
                p = subset(p, FULL[-1], 6)
            if nd in (5, 7):
                main_key = "primary" if nd == 7 else f"compact_control{COMPACT[-1]}"
                metrics.append(dict(case=main_key, J=j, **metric(p.h, p.n)))
                families = (
                    ("compact", "closed_full")
                    if nd == 7
                    else ("compact_control", "excitations", "closed_widths")
                )
                for family in families:
                    h, n, s, stops = sections(p, family)
                    fac = signature.factor(h, n, stops)
                    keys = [
                        row["case"]
                        for row in seq
                        if row["series"] == family and row["case"] != "closed_full7"
                    ]
                    for key, k in zip(keys, stops, strict=True):
                        if (key, j) in solutions:
                            continue
                        bd, diag = shifted.solve(
                            h[:k, :k], n[:k, :k], s[:, :k], p.release, fac, jobs=jobs
                        )
                        solutions[key, j] = bd, diag
                        print(key, j, k, flush=True)
                        if key == "primary":
                            sensitivity.append(shifted.perturb(h, n, s, bd, fac, jobs))
                        if key == main_key:
                            for en in (0.0, shifted.LIMIT):
                                checks.append(
                                    dict(case=key, J=j, **shifted.endpoint(h, n, s, bd, en, jobs))
                                )
                    del fac, h, n, s
            if nd == 5:
                del p
                ext = expanded.extensions(j, fit, clusters, spec, COMPACT[-1], jobs)
                for data in expanded.insert(j, base, ext, ANCHOR):
                    for key, b in cases.items():
                        if (key, j) in solutions or b.nd != nd or b.open_widths != len(data[2]):
                            continue
                        p = expanded.direct_match(j, *data, split=b.split_fm)
                        solutions[key, j] = single(key, p, jobs, metrics)
                del ext, data
            elif nd != 7:
                key = f"intrinsic{nd}"
                solutions[key, j] = single(key, p, jobs, metrics)
            del p, base
    write(out, solutions, metrics, checks, spectra)
    study.save_csv(Path(out) / "rounding.csv", sensitivity)


def subset(p, compact, widths):
    h, n, s = p.select(compact, int(p.tiers.max()), widths)
    mask = p.radial < widths
    return replace(p, h=h, n=n, s=s, tiers=p.tiers[mask], radial=p.radial[mask])


def single(key, p, jobs, metrics):
    print(key, p.j, len(p.h), flush=True)
    metrics.append(dict(case=key, J=p.j, **metric(p.h, p.n)))
    factor = signature.factor(p.h, p.n, [len(p.h)])
    return shifted.solve(p.h, p.n, p.s, p.release, factor, jobs=jobs)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("run/continuum/expanded/scattering"))
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args(argv)
    with threadpool_limits(limits=1):
        generate(args.out, args.jobs)


if __name__ == "__main__":
    main()
