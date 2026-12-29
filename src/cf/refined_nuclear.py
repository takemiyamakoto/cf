"""Extend the deuteron and compact grids by one level at fixed radial resolution."""

import argparse
import csv
import json
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from threadpoolctl import threadpool_limits

from . import coupled, interior_integrals, shifted, study, surface_transport, tail_accuracy
from . import four_body as fb
from . import interior_basis as ib
from . import interior_study as direct
from . import plateau_study as plateau

BASELINE = Path("results/plateau/expanded/scattering")
# A short-distance probe chosen using the isolated deuteron. The D-wave
# tail and binding improve, with a small increase in peak S-wave tail error.
ADDED_FM = 0.15
PRIMARY = plateau.Case()


@dataclass(frozen=True)
class Case(plateau.Case):
    nd: int = 13
    grid: str = "refined"

    @property
    def size(self):
        return 13, 4, 224


DEUTERON = Case()
COMPACT = Case(nd=12, compact=224)
LARGEST = Case(compact=224, closed=9)


def schedule():
    """Advance the d and compact scans and the joint ladder by one step."""
    cases, sequence = {}, []
    for tag, key, levels, addition in (
        ("join", "radius", plateau.RADII, None),
        ("deuteron", "nd", (10, 11, 12), DEUTERON),
        ("trimers", "pairs", (13, 14, 15, 16), None),
        ("open", "opened", (17, 18, 19, 20), None),
        ("compact", "compact", (128, 160, 192), COMPACT),
        ("closed", "closed", (6, 7, 8, 9), None),
    ):
        trials = [replace(PRIMARY, **{key: size}) for size in levels]
        if addition is not None:
            trials.append(addition)
        for t in trials:
            cases[t.name] = t
            sequence.append(dict(series=tag, case=t.name, size=getattr(t, key)))
    combined = [
        replace(PRIMARY, nd=10 + i, pairs=14 + i, opened=18 + i, closed=7 + i, compact=128 + 32 * i)
        for i in range(3)
    ]
    for size, t in enumerate([*combined, LARGEST], 1):
        cases[t.name] = t
        sequence.append(dict(series="combined", case=t.name, size=size))
    return cases, sequence


def lengths():
    """Keep all original S and D functions, appending one short Jacobi scale."""
    return np.r_[np.geomspace(*tail_accuracy.PRODUCTION_ENDPOINTS, 12), ADDED_FM]


def basis(j, jobs=1):
    d, t, m = LARGEST.size
    return ib.make(j, plateau.widths(), nd=d, nt=t, compact=m, jobs=jobs, d_lengths=lengths())


def primitive(b, jobs=1):
    return interior_integrals.elements(
        b.rows, b.j, b.fit, LARGEST.radius, jobs=jobs, nq=LARGEST.nodes
    )


def parent_rows(nd, count, total):
    """Indices after removing the last S and D functions from each D-D product.

    The first count blocks contain unordered products in packed triangular
    order. The trimer and compact rows follow these blocks unchanged.
    """
    i, j = np.triu_indices(2 * nd)
    keep = ~np.isin(i, [nd - 1, 2 * nd - 1]) & ~np.isin(j, [nd - 1, 2 * nd - 1])
    selected = np.arange(count * len(i)).reshape(count, -1)[:, keep]
    return np.r_[selected.ravel(), np.arange(count * len(i), total)]


def _raw(path, n):
    matrix = np.load(path, mmap_mode="r", allow_pickle=False)
    if matrix.shape != (2, 2, n, n) or matrix.dtype != np.float64:
        raise ValueError("unexpected primitive matrix file")
    return matrix


def _parent(b, y, jobs):
    # Force the original grid exactly. Greedy deletion based on the binding
    # energy would generally produce a *different* twelve-length basis.
    small = ib.make(
        b.j, b.widths, nd=12, nt=4, compact=b.compact, jobs=jobs, d_lengths=lengths()[:-1]
    )
    ids = parent_rows(13, len(b.widths), len(b.rows))
    for i, row in zip(ids, small.rows, strict=True):
        old = b.rows[i]
        # The final weight depends on the ground-state eigenvector and is
        # intentionally recomputed. It is absent from the raw integrals.
        if (
            old[1] != row[1]
            or old[3] != row[3]
            or not np.array_equal(old[0], row[0])
            or not np.array_equal(old[2], row[2])
        ):
            raise ValueError("inconsistent primitive row embedding")
    ix = np.ix_(ids, ids)
    if isinstance(y, Path):
        # Advanced indexing copies a word. Give each input word a separate
        # mapping lifetime so all four need never be resident with the copy.
        return small, tuple(
            tuple(_raw(y, len(b.rows))[i, j][ix] for j in range(2)) for i in range(2)
        )
    return small, tuple(tuple(word[ix] for word in matrix) for matrix in y)


def _checkpoint(path, case, pair, diag, checks):
    native, moved = pair
    tmp = path.with_suffix(".tmp")
    with tmp.open("wb") as f:
        np.savez(
            f,
            J=native.J,
            case=json.dumps(asdict(case)),
            lengths=lengths(),
            widths=plateau.widths(),
            window=shifted.WINDOW,
            release=native.release,
            native=native.coefficients,
            moved=moved.coefficients,
            diagnostics=json.dumps(diag, default=float, allow_nan=False),
            checks=json.dumps(checks, default=float, allow_nan=False),
        )
    tmp.replace(path)


def _dimension(j, case):
    # All unordered excited deuteron products and all excited trimers
    # in each retained partial wave, as well as ground channels and distortions.
    excited = case.nd * (2 * case.nd + 1) - 1 + (j + 2) * (4 * case.pairs - 1)
    return (3 + j) * case.opened + case.closed * excited + (2 + j) * case.compact


def _load(path, j, case):
    with np.load(path, allow_pickle=False) as data:
        if (
            data["J"].item() != j
            or json.loads(data["case"].item()) != asdict(case)
            or not np.array_equal(data["lengths"], lengths())
            or not np.array_equal(data["widths"], plateau.widths())
            or not np.array_equal(data["window"], shifted.WINDOW)
        ):
            raise ValueError(f"incompatible checkpoint {path}")
        diag = json.loads(data["diagnostics"].item())
        if diag["accepted"] is not True or diag["dimension"] != _dimension(j, case):
            raise ArithmeticError(f"rejected checkpoint {path}")
        q = data["release"]
        native = shifted.Response(j, case.radius, q, data["native"])
        moved = shifted.Response(j, 40.0, q, data["moved"])
        return (native, moved), diag, json.loads(data["checks"].item())


def solve_spin(b, y, out, jobs=1, *, resume=False):
    """Solve one spin from primitive arrays or a read-only (2,2,n,n) memory map.

    A .npy path lets us unmap the full array before contracting its smaller
    submatrix. Each completed trial is checkpointed separately. Use resume only with
    the same input integrals in a dedicated checkpoint directory.
    """
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    raw = Path(y) if isinstance(y, (str, Path)) else None
    if (
        b.j not in direct.SPINS
        or b.compact != LARGEST.compact
        or not np.array_equal(b.widths, plateau.widths())
        or not np.array_equal(b.states[0].s.widths[:, 0, 0], 1 / lengths() ** 2)
        or (raw is None and (len(y) != 2 or any(len(v) != 2 for v in y)))
    ):
        raise ValueError("expected the enlarged primitive grid and both words of N,H")
    with threadpool_limits(limits=1):
        for trials in ((DEUTERON, LARGEST), (PRIMARY, COMPACT)):
            pending = {}
            for case in trials:
                path = out / f"{b.j}-{case.name}.npz"
                if resume and path.is_file():
                    _load(path, b.j, case)
                else:
                    pending[case] = path
            if not pending:
                continue
            trial = max(pending, key=lambda t: t.closed)
            # Map only during each rotation. Dropping the last reference
            # releases the resident pages before the larger factorizations.
            if trial.nd == LARGEST.nd:
                grid, matrices = b, _raw(raw, len(b.rows)) if raw else y
            else:
                grid, matrices = _parent(b, raw if raw else y, jobs)
            system = ib.contract(
                grid,
                *matrices,
                trial.radius,
                jobs=jobs,
                closed_ids=sorted(direct.CLOSED[: trial.closed]),
            )
            del matrices
            for case, path in pending.items():
                print("solving", b.j, case.name, flush=True)
                pair, diag = direct.evaluate(system, case, jobs, orthogonal_open=True)
                if pair is None:
                    raise ArithmeticError(f"rejected J={b.j} {case.name}: {diag}")
                checks = list(direct.screen(system, case)) if case == DEUTERON else []
                _checkpoint(path, case, pair, diag, checks)
            del system


def _read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _retained(baseline, cases):
    """Require the original case definitions, radial indices and accepted solves."""
    old, _ = plateau.schedule()
    table = {r["case"]: r for r in _read(baseline / "convergence.csv")}
    diagnostics = {
        (int(row.pop("J")), row.pop("case")): row for row in _read(baseline / "diagnostics.csv")
    }
    answers = {}
    for name, t in cases.items():
        if name not in old:
            continue
        row = table[name]
        if (
            old[name] != t
            or any(row[k] != str(v) for k, v in asdict(t).items())
            or list(map(int, row["open_indices"].split())) != t.open_ids
            or list(map(int, row["closed_indices"].split())) != sorted(direct.CLOSED[: t.closed])
        ):
            raise ValueError(f"mismatched baseline case {name}")
        # Native series were stored only for the five radius tests.
        native = (None, None)
        if t == replace(PRIMARY, radius=t.radius):
            native = coupled.load(baseline / "native" / f"r{t.radius}.npz")
        moved = coupled.load(baseline / f"{name}.npz")
        for raw, solution in zip(native, moved, strict=True):
            j = solution.J
            diag = diagnostics[j, name]
            if (
                solution.radius != 40
                or (raw is not None and raw.radius != t.radius)
                or diag["accepted"] != "True"
                or diag["dimension"] != row[f"j{j}_rank"]
                or int(diag["dimension"]) != _dimension(j, t)
                or not np.array_equal(
                    solution.release, [float(row["qp_mev"]), float(row["qn_mev"])]
                )
            ):
                raise ValueError(f"incompatible baseline solution J={j} {name}")
            answers[j, name] = (raw, solution), diag
    return answers


def _compare(reference, trial, diag):
    """Check the embedded 12-length solve against the independent old grid."""
    old, moved = reference
    native, new = trial
    grid = np.linspace(0.0, shifted.LIMIT, 41)
    if old.radius != native.radius or old.J != native.J:
        raise ValueError("inconsistent primary comparison")
    errors = dict(
        max_release_delta_mev=float(np.max(abs(moved.release - new.release))),
        native_series_relative=float(
            np.linalg.norm(native.coefficients - old.coefficients)
            / np.linalg.norm(old.coefficients)
        ),
        moved_series_relative=float(
            np.linalg.norm(new.coefficients - moved.coefficients)
            / np.linalg.norm(moved.coefficients)
        ),
        max_current_relative=float(np.max(abs(new.react(grid)[1] / moved.react(grid)[1] - 1))),
        threshold_relative=float(np.max(abs(fb.threshold(new)[1] / fb.threshold(moved)[1] - 1))),
    )
    if not all(x < 1e-8 for x in errors.values()):
        raise ArithmeticError(f"embedded primary did not reproduce baseline: {errors}")
    return dict(J=new.J, **errors, **diag)


def inventory(out, checkpoints=None, baseline=BASELINE):
    """Pair the two sets of spin checkpoints and the 20 unchanged solutions."""
    baseline = Path(baseline)
    checkpoints = Path(out if checkpoints is None else checkpoints)
    scattering = Path(out) / "scattering"
    cases, seq = schedule()
    results = _retained(baseline, cases)
    validation, transport = [], []
    checks = _read(baseline / "screen.csv")
    for j in direct.SPINS:
        for case in (PRIMARY, DEUTERON, COMPACT, LARGEST):
            name = case.name
            pair, diag, screen = _load(checkpoints / f"{j}-{name}.npz", j, case)
            if case == PRIMARY:
                validation.append(_compare(results[j, name][0], pair, diag))
            else:
                results[j, name] = pair, diag
            checks.extend(screen)
    expected = {(j, name) for j in direct.SPINS for name in cases}
    if results.keys() != expected:
        raise ValueError("incomplete spin pair inventory")
    expected_checks = {
        (j, t, s, k)
        for j in direct.SPINS
        for k in range(15, 21)
        for t, radii in (("plateau", plateau.RADII), ("refined", (42,)))
        for s in radii
    }
    actual = {(int(r["J"]), r["grid"], int(r["radius"]), int(r["opened"])) for r in checks}
    if actual != expected_checks or len(checks) != len(expected_checks):
        raise ValueError("incomplete Gram checks")
    # Test the eight stored native pairs against the exact coefficients
    # supplied for replay, including the unchanged five-radius scan.
    for (_, name), ((native, moved), _) in results.items():
        if native is None:
            continue
        for row in surface_transport.relocation_check(native, moved):
            if not row["max_current_change"] < 1e-9:
                raise ArithmeticError("inconsistent surface transport")
            transport.append(dict(case=name, **row))
    direct.inventory(scattering, results, checks, design=(cases, seq))
    plateau.save_native(scattering, results)
    for t in (DEUTERON, COMPACT, LARGEST):
        native = [results[j, t.name][0][0] for j in direct.SPINS]
        coupled.save(scattering / "native" / (t.name + ".npz"), native)
    study.save_csv(scattering / "transport.csv", transport)
    study.save_csv(scattering / "validation.csv", validation)
    tails = tail_accuracy.compare("production12", lengths()[:-1])
    tails.extend(tail_accuracy.compare("refined13", lengths()))
    study.save_csv(scattering / "tails.csv", tails)
    study.save_csv(
        scattering / "sources.csv",
        [dict(case=t.name, source=t.grid, primary_check=t == PRIMARY) for t in cases.values()],
    )


def build(out, jobs=1, baseline=BASELINE):
    if jobs < 1:
        raise ValueError("positive worker count required")
    with TemporaryDirectory() as checkpoints, threadpool_limits(limits=1):
        for j in direct.SPINS:
            b = basis(j, jobs)
            path = Path(checkpoints) / "primitive.npy"
            arrays = primitive(b, jobs)
            raw = np.lib.format.open_memmap(
                path, mode="w+", dtype=np.float64, shape=(2, 2, len(b.rows), len(b.rows))
            )
            for i in range(2):
                for k in range(2):
                    raw[i, k] = arrays[i][k]
            raw.flush()
            del raw, arrays
            solve_spin(b, path, checkpoints, jobs)
            path.unlink()
        inventory(out, checkpoints, baseline)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--jobs", default=1, type=int)
    parser.add_argument("--baseline", default=BASELINE, type=Path)
    args = parser.parse_args(argv)
    build(args.out, args.jobs, args.baseline)


if __name__ == "__main__":
    main()
