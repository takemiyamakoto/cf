"""Refine periodic PBE integration at fixed Gamma-point basis and Hamiltonians.

Each level uses a new Becke quadrature and a complete self-consistent solution
at all 17 separations. The occupation width, Gaussian basis, Coulomb fit,
ionic geometry and Bloch sampling stay fixed. The output of each level can
be passed to cf.inner.load_path as its source directory.
"""

import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import nullcontext
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import inner, qe, study
from . import inner_dft as dft

# Host, spectator hydrogen and active center. All angular rules have positive
# weights. The first level is the earlier nine-knot control, now on a full path.
GRIDS = {
    "fine": dft.FINE_GRID,
    "finer": ((60, 350), (40, 302), (90, 590)),
    "finest": ((70, 434), (48, 350), (104, 770)),
}
PROBES = (0.0, 0.20)


def _source(task, source):
    raw = (Path(source) / "periodic" / (task[0] + ".json")).read_bytes()
    base = json.loads(raw)
    if base["fine"] or base["extended"]:
        raise ValueError("expected the original fixed-basis periodic path")
    _validate(task, base)
    return base, hashlib.sha256(raw).hexdigest()


def _validate(task, data):
    _, c, strain, pair, _ = task
    record = dict(
        material=c.name,
        strain=strain,
        pair=list(pair),
        reference_a=c.atoms.get_distance(*pair),
        inner=data,
    )
    inner._grid(record)
    inner._check_energies(data, ("paths", 2, *task))


def matrices(task, base, cache):
    """Load a local same-geometry cache, or rebuild all matrices without a cache.

    matrix.npz contains (overlap, united Hamiltonian, perturbations) in
    positional order. fit.npy stores the triangular density-fitting factors.
    A shape check alone cannot identify an electronic geometry. The subsequent
    two-knot check also compares absolute energies to the published base grid.
    """
    if cache is None:
        cell, axis, fit = dft.setup(task)
        factors = dft._fitted(fit)
        values = dft.hamiltonians(cell, axis, fit)
    else:
        directory = Path(cache) / task[0]
        with np.load(directory / "matrix.npz", allow_pickle=False) as z:
            values = tuple(z[f"arr_{i}"] for i in range(3))
        factors = np.load(directory / "fit.npy", mmap_mode="r", allow_pickle=False)
    n = base["nao"]
    shapes = [(n, n), (n, n), (len(dft.RADII), n, n), (base["fit_rank"], n * (n + 1) // 2)]
    for a, shape in zip((*values, factors), shapes, strict=True):
        if a.dtype != np.float64 or a.shape != shape or not np.all(np.isfinite(a)):
            raise ValueError("invalid periodic matrix shape, type or values")
    if any(not np.array_equal(x, x.swapaxes(-1, -2)) for x in values):
        raise ValueError("asymmetric periodic matrix")
    if np.max(abs(values[-1][0])) > 1e-10:
        raise ValueError("nonzero united-center perturbation")
    return values, factors


def _check_cache(task, base, values, factors):
    indices = [dft.RADII.index(r) for r in PROBES]
    sample = (*values[:2], values[2][indices])
    fields = {}
    trial = dft.path(task, sample, factors, radii=PROBES, fields=fields)
    inner._check_energies(trial, ("paths", 2, *task))
    errors = [
        abs(row["finite_ha"] - base["points"][i]["finite_ha"]) * qe.HA_EV
        for row, i in zip(trial["points"], indices, strict=True)
    ]
    if (
        trial["grid_size"] != base["grid_size"]
        or abs(trial["min_overlap"] - base["min_overlap"]) > 1e-10
        or not max(errors) < 1e-6
    ):
        raise ArithmeticError(f"base grid replay mismatch for {task[0]}: {errors} eV")
    return fields, errors


def _metadata(level, digest):
    return dict(
        level=level,
        grid=[list(x) for x in GRIDS[level]],
        base_sha256=digest,
        probe_radii_a=list(PROBES),
    )


def _complete(dest, task, metadata):
    if not dest.exists():
        return False
    data = json.loads(dest.read_bytes())
    _validate(task, data)
    if not data["fine"] or data["extended"] or data.get("quadrature") != metadata:
        raise ValueError(f"mismatched result in {dest}")
    errors = np.asarray(data["base_errors_ev"])
    if errors.shape != (len(PROBES),) or not np.all((errors >= 0) & (errors < 1e-6)):
        raise ValueError(f"invalid base-grid check in {dest}")
    return True


def refine(task, source, cache, out, levels=tuple(GRIDS)):
    """Run one geometry sequentially, retaining only the last level's SCF seeds."""
    base, digest = _source(task, source)
    todo = []
    for level in levels:
        dest = Path(out) / level / "periodic" / (task[0] + ".json")
        meta = _metadata(level, digest)
        if not _complete(dest, task, meta):
            todo.append((dest, meta))
    if not todo:
        return
    values, factors = matrices(task, base, cache)
    seeds, errors = _check_cache(task, base, values, factors)
    for dest, meta in todo:
        fields = {}
        level = meta["level"]
        data = dft.path(
            task, values, factors, fine=True, quadrature=GRIDS[level], seeds=seeds, fields=fields
        )
        _validate(task, data)
        data.update(quadrature=meta, base_errors_ev=errors)
        dest.parent.mkdir(exist_ok=True, parents=True)
        tmp = dest.with_suffix(".tmp")
        study.save_json(tmp, data)
        tmp.replace(dest)
        print(task[0], level, data["grid_size"], "points", flush=True)
        seeds = fields


def _worker(*args):
    from pyscf import lib

    limit = lib.with_omp_threads(1) if lib.num_threads() > 1 else nullcontext()
    with threadpool_limits(limits=1), limit:
        refine(*args)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=Path("results/inner"))
    p.add_argument("--cache", type=Path, help="omit to recompute integrals and Coulomb factors")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--name", action="append", help="one path name, repeat to select several")
    p.add_argument(
        "--level", choices=GRIDS, action="append", help="default all in increasing order"
    )
    p.add_argument("--list", action="store_true", help="list names without running SCF")
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args(argv)
    tasks = list(dft.selections("periodic"))
    if args.name:
        tasks = [t for t in tasks if t[0] in args.name]
        if len(tasks) != len(args.name):
            p.error("unknown or repeated path name")
    if args.jobs < 1:
        p.error("expected at least one worker")
    if args.list:
        for task in tasks:
            print(task[0])
        return
    levels = tuple(k for k in GRIDS if not args.level or k in args.level)
    work = [(task, args.source, args.cache, args.out, levels) for task in tasks]
    if args.jobs == 1 or len(work) == 1:
        for job in work:
            _worker(*job)
    else:
        with ProcessPoolExecutor(max_workers=min(args.jobs, len(work))) as pool:
            jobs = [pool.submit(_worker, *job) for job in work]
            for f in as_completed(jobs):
                f.result()


if __name__ == "__main__":
    main()
