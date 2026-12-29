"""Integral precision, overlap diagnostics and independent nuclear basis scans."""

import argparse
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from scipy.linalg import lapack, solve_triangular
from threadpoolctl import threadpool_limits

from . import (
    continuum,
    continuum_study,
    coupled,
    coupled_study,
    expanded,
    intrinsic_extension,
    precision,
    radial_precision,
    radial_scan,
    shifted,
    signature,
    spinors,
    study,
)
from . import four_body as fb
from . import integral_basis as ib
from . import integral_match as im

COMPACT = (448, 1056, 1408, 1600, 1792)
ANCHOR = COMPACT[0]
CLOSED = (6, 7, 8, 9, 10)
TOLERANCES = (6, 7, 8, 9, 10)


@dataclass(frozen=True)
class Case:
    compact: int = ANCHOR
    step: int = 0
    closed: int = 10
    split_fm: int = 26
    opened: int = 15
    kernel: str = "mixed"
    exponent: int = 0
    solver: str = "refined"

    def dimensions(self, j, extra=None):
        d, t = (8, 16) if self.step < 0 else (14 + 2 * self.step, 100 + 4 * self.step)
        closed = d * (d + 1) // 2 - 1 + (2 + j) * (t - 1)
        compact = (2 + j) * self.compact if not self.exponent else (2 + j) * ANCHOR + extra
        return (j + 3) * (24 + self.opened) + self.closed * closed + compact


def schedule():
    base = Case()
    cases = {}
    sequence = []

    def add(series, items):
        for size, name, b in items:
            if cases.setdefault(name, b) != b:
                raise ValueError("ambiguous nuclear case")
            sequence.append(dict(series=series, case=name, size=size))

    anchor = "compact448"
    add(
        "compact",
        [
            (k, "primary" if k == COMPACT[-1] else f"compact{k}", replace(base, compact=k))
            for k in COMPACT
        ],
    )
    add(
        "closed_widths",
        [(k, anchor if k == 10 else f"closed{k}", replace(base, closed=k)) for k in CLOSED],
    )
    add(
        "intrinsic", [(k, anchor if not k else f"grid{k}", replace(base, step=k)) for k in range(4)]
    )
    add(
        "selection",
        [
            (k, f"selected{k}", replace(base, step=3, compact=COMPACT[-1], exponent=k))
            for k in TOLERANCES
        ],
    )
    add(
        "arithmetic",
        [
            (k, f"precision_{method}", replace(base, step=-1, compact=192, kernel=method))
            for k, method in enumerate(("binary", "mixed", "wide"))
        ],
    )

    def radial(width, r):
        return f"open{width}_r{r}", replace(base, opened=width, split_fm=r, solver="condensed")

    for width in (15, 16, 17, 18, 19):
        first = {18: 27, 19: 28}.get(width, 25)
        last = 38 if width == 19 else 30
        add(f"radius_{width}", [(r, *radial(width, r)) for r in range(first, last + 1)])
    add("open_widths_26", [(k, *radial(k, 26)) for k in range(12, 18)])
    add("open_widths_28", [(k, *radial(k, 28)) for k in range(15, 20)])
    return cases, sequence


def match(j, base):
    return expanded.direct_match(j, *base, split=26, interval=radial_precision.radial_interval)


def solve(j, p, stops, names, jobs, solutions, checks=None):
    """A single signed factorization with explicit pivots at each prefix."""
    fac = signature.factor(p.h, p.n, stops)
    for key, k in zip(names, stops, strict=True):
        print("solving", key, j, k, flush=True)
        bd, diag = shifted.solve(p.h[:k, :k], p.n[:k, :k], p.s[:, :k], p.release, fac, jobs=jobs)
        solutions[key, j] = (bd, diag)
    if checks is not None:
        del fac
        for en in (0.0, shifted.LIMIT):
            checks.append(dict(case=key, J=j, **shifted.endpoint(p.h, p.n, p.s, bd, en, jobs)))


def choose(p, j):
    """Preserve every cluster and the anchor. Rank only the additional compact functions."""
    b = len(p.n) - (2 + j) * (COMPACT[-1] - ANCHOR)

    def remainder(a):
        triangular, info = lapack.dpotrf(a[:b, :b], lower=1, clean=False)
        if info:
            raise ArithmeticError(f"invalid anchor at pivot {info}")
        x = solve_triangular(triangular, a[:b, b:], lower=True)
        return im.symmetric(a[b:, b:] - x.T @ x)

    norm = remainder(p.n)
    scale = np.sqrt(p.n.diagonal()[b:])
    if not np.all(scale > 0):
        raise ArithmeticError("invalid compact norm")
    gram = norm / (scale[:, None] * scale[None, :])
    tri, idx, r, info = lapack.dpstrf(gram, tol=1.0e-12, lower=1)
    if info < 0 or r < 1:
        raise ArithmeticError("failed pivoted Cholesky")
    ix = idx[:r] - 1
    diagonal = tri.diagonal()[:r] ** 2
    return b, ix, diagonal


def restricted(p, b, ix, pivots):
    counts = [int(np.sum(pivots >= 10.0 ** (-k))) for k in TOLERANCES]
    if counts[0] == 0 or np.any(np.diff(counts) <= 0):
        raise ArithmeticError("compact pivot levels are not distinct")
    ids = np.r_[:b, b + ix[: counts[-1]]]
    ij = np.ix_(ids, ids)
    return replace(p, h=p.h[ij], n=p.n[ij], s=p.s[:, ids]), [b + k for k in counts]


def inventory(out, solutions, metrics, pivots, checks, *, all_wide=False):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    cases, sequence = schedule()
    if solutions.keys() != {(k, j) for k in cases for j in (0, 2)}:
        raise ValueError("incomplete or unexpected response archives")
    if len(checks) != 4 or any(row["derivative_error"] >= 1e-7 for row in checks):
        raise ArithmeticError("endpoint disagreement")
    rates = []
    diagnostics = []
    condensed = []
    for key, b in cases.items():
        row = dict(case=key, **asdict(b))
        if all_wide and b.step >= 0:
            row["kernel"] = "wide"
        pair = []
        partial = []
        for j in (0, 2):
            bd, diag = solutions[key, j]
            extra = (
                int(np.count_nonzero(pivots[j][1] >= 10.0 ** (-b.exponent))) if b.exponent else 0
            )
            if bd.J != j or diag["dimension"] != b.dimensions(j, extra):
                raise ValueError(f"basis dimensions disagree for {key} J={j}")
            target = diagnostics if b.solver == "refined" else condensed
            target.append(dict(case=key, J=j, **diag))
            a, v = fb.threshold(bd)
            row[f"j{j}_rank"] = diag["dimension"]
            row[f"j{j}_real_a_fm"] = a.real
            row[f"j{j}_imag_a_fm"] = a.imag
            partial.extend((2 * j + 1) * v)
            pair.append(bd)
        np.testing.assert_allclose(pair[0].release, pair[1].release, rtol=1e-12)
        row.update(qp_mev=pair[0].release[0], qn_mev=pair[0].release[1])
        row.update(
            {
                name + "_kev_b": value
                for name, value in zip(coupled_study.LABELS, partial, strict=True)
            }
        )
        row.update(sp_kev_b=sum(partial[::2]), sn_kev_b=sum(partial[1::2]))
        rates.append(row)
        coupled.save(out / (key + ".npz"), pair)
    picks = [
        dict(J=j, order=i, extra_index=int(idx), squared_residual=pivot)
        for j, (ids, values) in sorted(pivots.items())
        for i, (idx, pivot) in enumerate(zip(ids, values, strict=True))
        if pivot >= 10.0 ** (-TOLERANCES[-1])
    ]
    for name, rows in (
        ("sequence", sequence),
        ("convergence", rates),
        ("diagnostics", diagnostics),
        ("condensed", condensed),
        ("metric", metrics),
        ("selection", picks),
        ("endpoints", checks),
    ):
        study.save_csv(out / (name + ".csv"), rows)


def margins(j, base, interior):
    """Retain failed matching trials alongside accepted Schur complements."""
    rows = []
    forms = im.condensed_checks(j, base)
    w, e = base[2:4]
    for count, blocks in forms.items():
        for r in range(24, 39, 2):
            a, b = im.interface_check(j, w, e, blocks, r)
            rows.append(
                dict(
                    trial="closed",
                    J=j,
                    closed=count,
                    opened=15,
                    split_fm=r,
                    norm_margin=a,
                    energy_margin=b,
                    status="positive" if min(a, b) > 0 else "indefinite",
                )
            )
    for count in range(15, 21):
        view = interior.subset(count)
        for r in range(24, 31):
            try:
                a, b = view.check(r)
                status = "positive" if min(a, b) > 0 else "indefinite"
            except np.linalg.LinAlgError:
                # The uncut Gaussian basis must pass before comparing the finite correction.
                if all(lapack.dpotrf(value, lower=1, clean=False)[1] == 0 for value in view.forms):
                    raise
                a = b = None
                status = "uncut_failure"
            rows.append(
                dict(
                    trial="open",
                    J=j,
                    closed=10,
                    opened=count,
                    split_fm=r,
                    norm_margin=a,
                    energy_margin=b,
                    status=status,
                )
            )
    return rows


def diagnostics(j, base, interior):
    """Assess the projection alternatives separately, without using them for rates."""
    n, h, w, e, _ = base
    m = len(w) * (3 + j)
    forms = interior.subset(len(w)).forms
    rows = []
    for order in (48, 64):
        a, b = im.projected_check(j, w, e, forms, order)
        rows.append(
            dict(
                J=j,
                order=order,
                method="mass",
                shift_mev=35.0,
                norm_margin=a,
                energy_margin=b,
                real_a_fm=None,
                sum_kev_b=None,
            )
        )
    # At zero energy the closed block is independent of both projection maps.
    full = h - 2 * e[0] * n
    correction, _ = precision._factor(full[m:, m:], n[m:, m:], 0.0)
    cross = np.vstack([full[:m, m:], n[:m, m:]])
    q = im.symmetric(cross @ correction(cross.T))
    for order, shift in [(k, 35.0) for k in (24, 32, 40, 48, 56, 64)] + [(64, 45.0), (64, 60.0)]:
        n0, h0, _, k, s, x, y, _ = im.dual_forms(j, w, e, order, shift)
        delta = n[:m, :m] - n0
        a = k + y.T @ (full[:m, :m] - h0 + shift * delta) @ y - shift * x.T @ delta @ x
        v = np.vstack([y, shift * (y - x)])
        g = s @ np.linalg.solve(im.symmetric(a - v.T @ q @ v), s.T)
        bd = shifted.Response(
            j, 40.0, -im.thresholds(e)[1:], np.stack([im.symmetric(g), np.zeros_like(g)])
        )
        length, beta = fb.threshold(bd)
        rows.append(
            dict(
                J=j,
                order=order,
                method="dual",
                shift_mev=shift,
                norm_margin=None,
                energy_margin=None,
                real_a_fm=length.real,
                sum_kev_b=(2 * j + 1) * sum(beta),
            )
        )
    return rows


def control(j, jobs, solutions, metrics):
    """Independent arithmetic comparison using identical binary inputs."""
    fit, states = spinors.states(4, 2, jobs)
    spec = continuum.spectra(fit, states, jobs)
    rows = ib.primitives(j, states, 192)
    scale, reference = spinors.elements(rows, j, fit, jobs, wide=True)
    result = []
    for kind in ("wide", "mixed", "binary"):
        if kind == "wide":
            arr = reference
        elif kind == "mixed":
            _, arr = ib.hybrid(j, fit, rows, jobs)
        else:
            _, arr = spinors.elements(rows, j, fit, jobs, compensated=True)
        p = match(j, ib.assemble(j, states, spec, scale, arr))
        name = "precision_" + kind
        metrics.append(dict(case=name, J=j, **continuum_study.metric(p.h, p.n)))
        solve(j, p, [len(p.n)], [name], jobs, solutions)
        delta = np.max(
            abs(arr[:, :, :2] - reference[:, :, :2]) * scale[:, None, None] * scale[None, :, None],
            axis=(0, 1),
        )
        result.append(
            dict(case=name, J=j, max_abs_norm_difference=delta[0], max_abs_h_difference=delta[1])
        )
    return result


def sector(j, levels, jobs, solutions, metrics, pivots, checks, all_wide):
    cases, seq = schedule()
    rows, locations = ib.union(j, levels, COMPACT[-1])
    scale, lower = ib.hybrid(j, levels[0][0], rows, jobs, all_wide=all_wide)

    def block(step, size, scale=scale, lower=lower):
        ix = locations[step][: (len(locations[step]) - (COMPACT[-1] - size) * (2 + j))]
        return ib.assemble(j, *levels[step][1:], scale, lower, ix)

    base = block(0, COMPACT[-1])
    p = match(j, base)
    metrics.append(dict(case="primary", J=j, **continuum_study.metric(p.h, p.n)))
    stops = [len(p.h) - (COMPACT[-1] - k) * (j + 2) for k in COMPACT]
    names = [s["case"] for s in seq if s["series"] == "compact"]
    solve(j, p, stops, names, jobs, solutions, checks)
    del p
    anchor = im.select(j, base, ANCHOR, 10)
    p = match(j, anchor)
    m = p.num * (j + 3)
    step = len(p.tiers) // 10
    ids = np.r_[:m, m + len(p.tiers) : len(p.h), m : m + 9 * step]
    ix = np.ix_(ids, ids)
    subset = replace(p, h=p.h[ix], n=p.n[ix], s=p.s[:, ids])
    stops = [len(ids) - (9 - k) * step for k in CLOSED[:-1]]
    names = [f"closed{k}" for k in CLOSED[:-1]]
    solve(j, subset, stops, names, jobs, solutions)
    del p, subset
    wider = ib.extend_open(j, levels[0], ANCHOR, anchor, radial_scan.ADDED, jobs, all_wide=all_wide)
    interior = radial_scan.eliminate(j, wider)
    del wider
    for name, b in cases.items():
        if b.solver == "condensed":
            solutions[name, j] = interior.subset(b.opened).solve(b.split_fm)
    probes = margins(j, anchor, interior)
    alternative = diagnostics(j, anchor, interior)
    del base, anchor
    for k in (1, 2, 3):
        p = match(j, block(k, ANCHOR))
        key = f"grid{k}"
        metrics.append(dict(case=key, J=j, **continuum_study.metric(p.h, p.n)))
        solve(j, p, [len(p.h)], [key], jobs, solutions)
        del p
    joint = block(3, COMPACT[-1])
    del block, lower, scale
    p = match(j, joint)
    del joint
    failed = lapack.dpotrf(p.n, lower=1, clean=False)[1]
    b, indices, diag = choose(p, j)
    pivots[j] = indices, diag
    subset, stops = restricted(p, b, indices, diag)
    trial = dict(
        J=j, attempted=len(p.n), first_nonpositive_pivot=failed, fixed=b, retained=stops[-1]
    )
    del p
    metrics.append(
        dict(case=f"selected{TOLERANCES[-1]}", J=j, **continuum_study.metric(subset.h, subset.n))
    )
    solve(j, subset, stops, [f"selected{k}" for k in TOLERANCES], jobs, solutions)
    return probes, alternative, trial


def write_checks(out, levels, probes, alternative, attempts, modes):
    spectra = []
    for i, (_, _, spec) in enumerate(levels):
        for label, cluster in zip(("d", "t", "h"), spec, strict=True):
            for k, value in enumerate(cluster.energies):
                spectra.append(
                    dict(
                        step=i,
                        cluster=label,
                        state=k,
                        energy_mev=value,
                        norm_error=cluster.norm_error,
                        residual_mev=cluster.residual_mev,
                    )
                )
    for name, table in (
        ("clusters", spectra),
        ("margins", probes),
        ("projection", alternative),
        ("joint", attempts),
        ("precision", modes),
    ):
        study.save_csv(out / (name + ".csv"), table)


def generate(out, jobs, all_wide=False):
    if jobs < 1:
        raise ValueError("jobs must be positive")
    levels = [intrinsic_extension.extension(k, jobs) for k in range(4)]
    solutions, pivots = {}, {}
    metrics, checks, probes, alternative, attempts, modes = [], [], [], [], [], []
    for j in (0, 2):
        modes.extend(control(j, jobs, solutions, metrics))
        a, b, c = sector(j, levels, jobs, solutions, metrics, pivots, checks, all_wide)
        probes.extend(a)
        alternative.extend(b)
        attempts.append(c)
    inventory(out, solutions, metrics, pivots, checks, all_wide=all_wide)
    write_checks(out, levels, probes, alternative, attempts, modes)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("run/integrals/expanded/scattering"))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument(
        "--all-wide",
        action="store_true",
        help="use two-word spatial algebra for every four-body primitive in the scan",
    )
    args = parser.parse_args(argv)
    with threadpool_limits(limits=1):
        generate(args.out, args.jobs, args.all_wide)


if __name__ == "__main__":
    main()
