"""Controlled growth of the compact four-body basis with a single projected Hamiltonian."""

import argparse
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import coupled as c
from . import coupled_basis as cb
from . import coupled_nn, coupled_study, study
from . import four_body as fb
from . import tensor_basis as tb

SETTINGS = coupled_study.MODELS["large"]
# Four-body strength from the archived large calibration, fixed across every size.
FORCE = 49.162492312074974
SIZES = (96, 192, 320, 448, 600)
TOL = 1.0e-15
DEGREE = 72
RADIUS = 40.0


def prefix(full, size):
    """Each basis orders all channel columns before the common Sobol sequence."""
    nr = len(full.widths)

    def stop(spin):
        return len(tb.CHANNELS[spin]) * nr + size

    if size < 0 or any(stop(s) > len(m[0]) for (_, s), m in full.diagonal.items()):
        raise ValueError("compact prefix exceeds the available basis")

    def square(key, a):
        k = stop(key[1])
        return a[..., :k, :k]

    def tensor(blocks):
        return {(i, j): a[: stop(i), : stop(j)] for (i, j), a in blocks.items()}

    return c.Model(
        full.clusters,
        full.widths,
        {k: (square(k, n), square(k, h)) for k, (n, h) in full.diagonal.items()},
        tensor(full.sd),
        tensor(full.dd),
        {k: square(k, a) for k, a in full.hyper.items()},
    )


def solve(full, size):
    model = prefix(full, size)
    sectors = c.blocks(model, radius=RADIUS, num=DEGREE, tol=TOL)
    for (_, s), block in sectors.items():
        if len(block.ham) != size + len(tb.CHANNELS[s]) * DEGREE:
            raise ArithmeticError("metric truncation would break nesting")
    pair, _ = c.diagonalize(model, sectors, radius=RADIUS, four_index=0, four_strength=FORCE)
    return pair, min(b.min_norm for b in sectors.values())


def build(size, jobs):
    """Build a single shared set of primitive and contracted matrix elements."""
    nd, nt, nr, _, seed, largest = SETTINGS
    settings = (nd, nt, nr, size, seed, largest)
    fit = coupled_nn.calibrate()
    raw = cb.primitives(settings, [fit.cutoff], jobs, fit.central_cutoff)
    hyper = cb.four_force(settings, [2.0], jobs)
    return c.contract(settings, raw, fit, 0, hyper)


def diagnostics(case, size, pair, min_norm):
    """Use unpolarized beam S factors and currents for unit entrance surface value."""
    nd, nt, nr, _, seed, largest = SETTINGS
    row = dict(
        case=case,
        compact=size,
        nd=nd,
        nt=nt,
        nr=nr,
        seed=seed,
        largest_fm=largest,
        radius_fm=RADIUS,
        degree=DEGREE,
        norm_cut=TOL,
        min_norm=min_norm,
        four_radius_fm=2.0,
        four_body_mev=FORCE,
        qp_mev=pair[0].release[0],
        qn_mev=pair[0].release[1],
        alpha_mev=2 * coupled_nn.BINDING - pair[0].poles[0],
    )
    parts, flux = [], []
    grid = np.linspace(0.0, 1.0e-4, 41)
    for s in pair:
        j = s.J
        _, partial = fb.threshold(s)
        parts.extend((2 * j + 1) * partial)
        L, beta, _ = s.react(grid)
        if np.any(beta <= 0) or np.any(L.real <= 0):
            raise ArithmeticError("nonpositive flux or surface derivative")
        flux.append(beta)
        row[f"j{j}_rank"] = len(s.poles)
        row[f"j{j}_min_abs_pole_mev"] = np.min(abs(s.poles))
        row[f"j{j}_flux_error"] = np.max(abs(L.imag + beta.sum(axis=-1)))
    row.update({k + "_kev_b": v for k, v in zip(coupled_study.LABELS, parts, strict=True)})
    row.update(sp_kev_b=sum(parts[::2]), sn_kev_b=sum(parts[1::2]))
    return row, np.array(parts), np.column_stack(flux)


def growth(out, solutions):
    """Compare adjacent compact prefixes without refitting any strength."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    prev = None
    for size, (pair, min_norm) in solutions:
        case = "primary" if size == SIZES[-1] else f"n{size:04d}"
        row, parts, beta = diagnostics(case, size, pair, min_norm)
        delta_branch = delta_partial = delta_flux = None
        passed = None
        if prev is not None:
            p, b = prev
            delta_branch = np.max(
                abs(parts.reshape((-1, 2)).sum(axis=0) / p.reshape((-1, 2)).sum(axis=0) - 1)
            )
            delta_partial = np.max(abs(parts / p - 1))
            delta_flux = np.max(abs(beta / b - 1))
            passed = bool(max(delta_branch, delta_partial, delta_flux) < 0.01)
        prev = parts, beta
        row.update(
            max_branch_change=delta_branch,
            max_partial_change=delta_partial,
            max_flux_change=delta_flux,
            step_below_one_percent=passed,
        )
        rows.append(row)
        c.save(out / (case + ".npz"), pair)
        print(case, row["sp_kev_b"], row["sn_kev_b"], delta_branch, flush=True)
    if [r["compact"] for r in rows] != list(SIZES):
        raise ValueError("incomplete size sequence")
    study.save_csv(out / "convergence.csv", rows)
    study.save_csv(
        out / "sequence.csv",
        [dict(series="compact", case=r["case"], size=r["compact"]) for r in rows],
    )
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--out", type=Path, default=Path("run/resolved/nested/scattering"))
    args = parser.parse_args(argv)
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    with threadpool_limits(limits=1):
        model = build(SIZES[-1], args.jobs)
        growth(args.out, ((size, solve(model, size)) for size in SIZES))


if __name__ == "__main__":
    main()
