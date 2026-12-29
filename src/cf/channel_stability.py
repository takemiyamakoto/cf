"""Compare all six coherent driven and thermal rates at fixed crystal settings.

The final window tests consecutive changes. The full-scan span compares the
largest and smallest rates for *one* setting before maximizing over settings.
"""

import argparse
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import (
    approach,
    coupled,
    dynamics,
    extended_replay,
    inner,
    nonlinear,
    nuclear,
    precise_replay,
    resolved_compare,
    study,
    tensor_replay,
)
from .inner_figure import _read
from .resolved_compare import LIMIT_PCT, WINDOW
from .thermal_stability import KEY, LOGS, RATES

EVENTS = tuple(f"log10_{c}" for c in (*tensor_replay.CHANNELS, "p", "n", "events"))


def _batch(args):
    """Share the same nuclear models among a worker's crystal trajectories."""
    files, records, cache = args
    plan, mesh = study.Plan(), nonlinear.Mesh()
    driven, thermal = [], []
    with threadpool_limits(limits=1):
        models = {p.stem: coupled.load(p) for p in files}
        for pair in models.values():
            if any(b.radius != extended_replay.RADIUS for b in pair) or not np.array_equal(
                pair[0].release, pair[1].release
            ):
                raise ValueError("expected paired 40 fm models with a common release")
        for record in records:
            surface = inner.Surface(record, "direct")
            state = extended_replay._trajectory(cache, record, "direct", mesh)
            steps = mesh.steps_for_gap(state.energies_ev[1] - state.energies_ev[0])
            base = dict(
                **inner._identity(record),
                variant="direct",
                levels=mesh.levels,
                dx_a=mesh.dx_a,
                steps=steps,
            )
            transfer = {state.radius: state.transfer}
            weights = {t: dynamics.gibbs(state.energies_ev, t) for t in plan.temperatures_k}
            phases = {p: state.observe(p) for p in plan.phases_deg}
            for name, pair in models.items():
                matches = [
                    tensor_replay._match(b, surface, state, transfer, quintet=bool(j))
                    for j, b in enumerate(pair)
                ]
                amplitude = np.vstack([m.amplitude for m in matches])
                release = np.concatenate([m.release_ev for m in matches])
                for temp, populations in weights.items():
                    rates = abs(amplitude) ** 2 @ populations
                    thermal.append(
                        dict(
                            **base,
                            temperature_k=temp,
                            case=name,
                            **tensor_replay._totals(rates, rates=True),
                        )
                    )
                for phase, (density, work) in phases.items():
                    # Each product has its own coherent quadratic form.
                    # Only the resulting counts can be summed across products.
                    counts = nuclear.events(amplitude, density)
                    duration = work["duration_fs"]
                    cost = work["positive_work_ev"]
                    driven.append(
                        dict(
                            **base,
                            temperature_k=plan.drive_temperature_k,
                            phase_deg=phase,
                            case=name,
                            duration_fs=duration,
                            positive_work_ev=cost,
                            **tensor_replay._totals(counts),
                            **tensor_replay._totals(counts / (duration * 1e-15), rates=True),
                            **tensor_replay._gains(counts, release, cost),
                        )
                    )
    return driven, thermal


def _key(row, fields=KEY):
    return tuple(str(row[f]) for f in fields)


def _compare(row, expected, fields):
    for f in fields:
        if not abs(row[f] - float(expected[f])) < 1.0e-9:
            raise ArithmeticError(
                f"channel replay disagrees on {f} at {_key(row)} for {row['case']}"
            )


def _verify(source, models, driven, thermal):
    """Bind every count and thermal rate to the paired scattering archive."""
    primary = precise_replay._group(source, "driven.csv", "phase_deg")
    passive = precise_replay._group(source, "thermal.csv", "temperature_k")
    if not primary or primary.keys() != passive.keys():
        raise ValueError("mismatched direct crystal paths")
    remaining = {(c, key) for c, group in models.items() for key in group}
    for r in driven:
        key = _key(r, resolved_compare.KEY)
        case = r["case"]
        if (case, key) not in remaining:
            raise ValueError("duplicate or unmatched driven case")
        remaining.remove((case, key))
        _compare(
            r,
            dict(zip(resolved_compare.LOGS, models[case][key], strict=True)),
            resolved_compare.LOGS,
        )
        if case == "primary":
            reference = primary[_key(r)][r["phase_deg"]]
            _compare(r, reference, EVENTS)
            for f in ("duration_fs", "positive_work_ev", "temperature_k"):
                if not math.isclose(r[f], float(reference[f]), rel_tol=1.0e-12):
                    raise ValueError(f"inconsistent {f} in primary drive")
    if remaining:
        raise ValueError("incomplete driven channel replay")

    table = source / "thermal_variations.csv"
    archived = {}
    if table.exists():
        for r in _read(table):
            key = (r["case"], _key(r), float(r["temperature_k"]))
            if key in archived:
                raise ValueError("duplicate thermal variation")
            archived[key] = r
    remaining = {(c, k, t) for c in models for k, group in passive.items() for t in group}
    if table.exists() and archived.keys() != remaining:
        raise ValueError("incomplete thermal variations")
    for r in thermal:
        key = (r["case"], _key(r), r["temperature_k"])
        if key not in remaining:
            raise ValueError("duplicate or unmatched thermal case")
        remaining.remove(key)
        if key[0] == "primary":
            _compare(r, passive[key[1]][key[2]], LOGS)
        if archived:
            _compare(r, archived[key], LOGS)
    if remaining:
        raise ValueError("incomplete thermal channel replay")


def _metrics(x, label):
    maxima = x.reshape(-1, len(RATES)).max(axis=0)
    fields = {f"max_{c}_{label}_pct": v for c, v in zip(RATES, maxima, strict=True)}
    fields[f"max_{label}_pct"] = maxima.max()
    fields[f"worst_{label}_channel"] = RATES[int(maxima.argmax())]
    return fields


def _status(x):
    return "stable" if np.max(x) < LIMIT_PCT else "unstable"


def summarize(mode, rows, sequences):
    """Compare each setting to itself. Rates are base-10 logs of s⁻¹ per pair."""
    if mode not in {"driven", "thermal"}:
        raise ValueError("expected driven or thermal")
    fields = KEY + ("temperature_k",) + (("phase_deg",) if mode == "driven" else ())
    data = defaultdict(lambda: defaultdict(dict))
    for r in rows:
        values = [float(r[k]) for k in LOGS]
        key = _key(r, fields)
        group = data[r["material"]][r["case"]]
        if key in group or not np.isfinite(values).all():
            raise ValueError("duplicated or nonfinite channel rates")
        group[key] = values
    if not data or not sequences:
        raise ValueError("empty channel replay or scan")
    steps, summary = [], []
    for series, seq in sequences.items():
        sizes, cases = zip(*seq, strict=True)
        for material, models in sorted(data.items()):
            settings = sorted(models["primary"])
            if not settings or any(models[c].keys() != models["primary"].keys() for c in cases):
                raise ValueError("missing fixed setting in channel series")
            base = dict(mode=mode, series=series, material=material, settings=len(settings))
            logs = np.array([[models[c][k] for k in settings] for c in cases])
            with np.errstate(over="raise"):
                changes = 100 * np.abs(np.expm1(math.log(10) * np.diff(logs, axis=0)))
                spans = 100 * np.expm1(math.log(10) * np.ptp(logs, axis=0))
            for i, x in enumerate(changes):
                steps.append(
                    dict(
                        **base,
                        prior=cases[i],
                        prior_size=sizes[i],
                        case=cases[i + 1],
                        size=sizes[i + 1],
                        **_metrics(x, "change"),
                        step_below_one_percent=bool(x.max() < LIMIT_PCT),
                    )
                )
            tail = changes[-WINDOW:]
            enough = len(tail) == WINDOW
            passed = np.max(tail, axis=(0, 2)) < LIMIT_PCT
            summary.append(
                dict(
                    **base,
                    first=cases[0],
                    final=cases[-1],
                    increases=len(changes),
                    tested=len(tail),
                    passed=int(passed.sum()) if enough else None,
                    status=_status(tail) if enough else "insufficient",
                    **_metrics(tail, "change"),
                    span_status=_status(spans),
                    **_metrics(spans, "span"),
                )
            )
    return summary, steps


def render(
    source, cache, jobs=1, *, electronic=Path("results/inner"), outer=Path("results/nonlinear")
):
    source, cache = Path(source), Path(cache)
    if jobs < 1 or cache.resolve() in (source.resolve(), (source / "scattering").resolve()):
        raise ValueError("positive jobs and a separate trajectory cache required")
    scans, _, models = resolved_compare._inputs(source)
    files = sorted((source / "scattering").glob("*.npz"))
    if sorted(models) != [f.stem for f in files]:
        raise ValueError("paired nuclear inventory mismatch")
    records = [inner.load_path(electronic, outer, task) for task in approach.datasets()]
    if not records:
        raise ValueError("missing crystal paths")
    workers = min(jobs, len(records))
    batches = [
        (files, records[len(records) * i // workers : len(records) * (i + 1) // workers], cache)
        for i in range(workers)
    ]
    results = inner._map(_batch, batches, workers)
    driven, thermal = ([r for group in results for r in group[i]] for i in (0, 1))
    _verify(source, models, driven, thermal)
    tables = {"driven": driven, "stability": [], "steps": []}
    # thermal_stability already archives all six rates at each temperature.
    # Write a copy only when this is the first thermal replay.
    if not (source / "thermal_variations.csv").exists():
        tables["thermal"] = thermal
    for mode, rows in (("driven", driven), ("thermal", thermal)):
        summary, steps = summarize(mode, rows, scans)
        tables["stability"].extend(summary)
        tables["steps"].extend(steps)
    for name, rows in tables.items():
        study.save_csv(source / f"channel_{name}.csv", rows)
    return tables


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    tables = render(**vars(args))
    for name, rows in tables.items():
        print(f"{len(rows)} rows in channel_{name}.csv")


if __name__ == "__main__":
    main()
