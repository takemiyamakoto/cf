"""Recompute unforced rates by nuclear basis at the archived 40 fm surface."""

import argparse
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import coupled, dynamics, nuclear, study, tensor_replay
from .inner_figure import _read
from .resolved_compare import LIMIT_PCT, WINDOW, _sequence

KEY = ("material", "strain", "bond", "mesh", "variant", "levels", "dx_a", "steps")
TEMPERATURES = (100.0, 300.0)
RATES = (*tensor_replay.CHANNELS, "p", "n", "rate")
LOGS = tuple(f"log10_{c}_s" for c in RATES)
SIZE = 40
RADIUS_FM = 40.0


def _key(row):
    return tuple(row[k] for k in KEY)


def _spectra(source):
    groups = defaultdict(list)
    for row in _read(source / "levels.csv"):
        if row["variant"] == "direct":
            groups[_key(row)].append(row)
    if not groups:
        raise ValueError("missing direct paths")
    for key, rows in groups.items():
        rows.sort(key=lambda r: int(r["level"]))
        if int(rows[0]["levels"]) != SIZE or [int(r["level"]) for r in rows] != list(range(SIZE)):
            raise ValueError("expected one complete 40-level spectrum per path")
        e = np.array([float(r["e_ev"]) for r in rows])
        if not np.isfinite(e).all() or np.any(np.diff(e) <= 0):
            raise ValueError("invalid vibrational spectrum")
        fields = ("local_j{}_ev", "ln_j{}_u_match", "ln_j{}_P", "ln_j{}_Q_fm")
        x, other = (
            np.array([[float(r[f.format(j)]) for f in fields] for r in rows]) for j in (0, 2)
        )
        if not np.array_equal(x, other) or not np.isfinite(x).all():
            raise ValueError("expected common finite exterior data for both spin sectors")
        if np.any((x[:, 0] <= 0) | (x[:, 0] > 100)):
            raise ValueError("local nuclear energy outside 0–100 eV")
        groups[key] = (x, np.stack([dynamics.gibbs(e, t) for t in TEMPERATURES]))
    return groups


def _reference(source, paths):
    rows = [r for r in _read(source / "thermal.csv") if r["variant"] == "direct"]
    reference = {(_key(r), float(r["temperature_k"])): r for r in rows}
    if len(reference) != len(rows) or reference.keys() != {
        (k, t) for k in paths for t in TEMPERATURES
    }:
        raise ValueError("mismatched primary thermal settings")
    return reference


def _rates(pair, batch):
    # The two incident spin sectors share the archived barrier, but have
    # independent energy-dependent entrance derivatives and outgoing fluxes.
    if any(b.radius != RADIUS_FM for b in pair):
        raise ValueError("thermal replay requires every nuclear radius to be 40 fm")
    local, *transfer = np.concatenate([x for x, _ in batch]).T
    amplitudes = []
    for j, boundary in zip((0, 2), pair, strict=True):
        a, _, _ = nuclear.amplitudes(transfer, boundary, local)
        amplitudes.append(math.sqrt(2 * j + 1) * a)
    partial = abs(np.vstack(amplitudes)) ** 2
    if partial.shape != (6, len(local)) or not np.isfinite(partial).all() or np.any(partial <= 0):
        raise ArithmeticError("expected six positive reaction rates per level")
    weights = np.stack([p for _, p in batch])
    return weights @ partial.T.reshape(len(batch), SIZE, 6)


def _variations(source, paths, reference, files):
    # Evaluate every nuclear variation on the same small batch before moving
    # to the next set of energies. Cases with identical thresholds then reuse
    # the cached free outgoing waves. Preserve the original case-major order.
    cases = [(file, coupled.load(file), []) for file in files]
    keys = list(paths)
    for offset in range(0, len(keys), 6):
        group = keys[offset : offset + 6]
        for file, pair, rows in cases:
            rates = _rates(pair, [paths[k] for k in group])
            for key, spectra in zip(group, rates, strict=True):
                for temp, partial in zip(TEMPERATURES, spectra, strict=True):
                    values = tensor_replay._totals(partial, rates=True)
                    if file.stem == "primary":
                        prior = reference[key, temp]
                        if not all(abs(values[k] - float(prior[k])) < 1e-9 for k in LOGS):
                            raise ArithmeticError(f"primary rate mismatch at {key}, {temp} K")
                    rows.append(
                        dict(zip(KEY, key, strict=True))
                        | dict(temperature_k=temp, case=file.stem, **values)
                    )
    return [row for _, _, rows in cases for row in rows]


def _steps(rows, sequences):
    by_crystal = defaultdict(lambda: defaultdict(dict))
    for r in rows:
        by_crystal[r["material"]][r["case"]][_key(r), r["temperature_k"]] = [r[k] for k in LOGS]
    for series, seq in sequences.items():
        for crystal, models in sorted(by_crystal.items()):
            keys = sorted(models["primary"])
            logs = np.array([[models[c][k] for k in keys] for _, c in seq])
            with np.errstate(over="raise"):
                changes = 100 * np.abs(np.expm1(math.log(10) * np.diff(logs, axis=0)))
            for i, step in enumerate(changes):
                prior_size, prior = seq[i]
                size, case = seq[i + 1]
                maxima = step.max(axis=0)
                tail = changes[max(0, i + 1 - WINDOW) : i + 1]
                status = "insufficient"
                if len(tail) == WINDOW:
                    status = "stable" if tail.max() < LIMIT_PCT else "unstable"
                yield dict(
                    series=series,
                    material=crystal,
                    prior=prior,
                    prior_size=prior_size,
                    case=case,
                    size=size,
                    settings=len(keys),
                    **{f"max_{c}_change_pct": x for c, x in zip(RATES, maxima, strict=True)},
                    max_change_pct=maxima.max(),
                    step_below_one_percent=bool(maxima.max() < LIMIT_PCT),
                    tested=len(tail),
                    window_max_change_pct=tail.max(),
                    status=status,
                )


def render(source, out):
    source, out = Path(source), Path(out)
    paths = _spectra(source)
    reference = _reference(source, paths)
    scattering = source / "scattering"
    files = sorted(scattering.glob("*.npz"))
    names = sorted(r["case"] for r in _read(scattering / "convergence.csv"))
    if names != [f.stem for f in files] or "primary" not in names:
        raise ValueError("incomplete nuclear archives")
    sequences = _sequence(scattering, names)
    with threadpool_limits(limits=1):
        variations = _variations(source, paths, reference, files)
    steps = list(_steps(variations, sequences))
    out.mkdir(exist_ok=True, parents=True)
    study.save_csv(out / "thermal_variations.csv", variations)
    study.save_csv(out / "thermal_steps.csv", steps)
    return variations, steps


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("results/resolved/spinors"))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    render(args.source, args.out or args.source)


if __name__ == "__main__":
    main()
