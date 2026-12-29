"""Compare rate and energy changes at fixed paths, spins and drive protocols.

Use the full Cartesian product of the available outer and inner grids on
each path. A completed SCF path is useful even before the rest of its
material finishes, but it cannot certify a material-wide comparison.
"""

import argparse
import csv
import hashlib
import json
import math
import platform
import sys
import zlib
from collections import defaultdict
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import scipy

from . import (
    approach,
    channel_stability,
    inner,
    inner_quadrature,
    interior_report,
    nonlinear,
    refined_nuclear,
    refined_pw,
    study,
    window_bound,
)
from .resolved_compare import LIMIT_PCT, WINDOW
from .thermal_stability import LOGS, RATES

BASE = Path("results/inner")
OUTER = Path("results/nonlinear")
GRIDS = ("base", *inner_quadrature.GRIDS)
LARGEST = refined_nuclear.LARGEST.name
MODES = ("driven", "thermal")
PROTOCOL = ("temperature_k", "phase_deg")


def _read(path):
    with Path(path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _series(name, grids):
    if not grids or GRIDS[: len(grids)] != tuple(grids):
        raise ValueError(f"nonconsecutive real-space grids for {name}")


def _meshes(name, grids):
    if not grids or list(range(2, max(grids) + 1, 2)) != list(grids):
        raise ValueError(f"nonconsecutive outer meshes for {name}")


def _mesh_folders(parent):
    return sorted(
        (p for p in parent.glob("k[0-9]*") if p.is_dir() and p.name[1:].isdecimal()),
        key=lambda p: int(p.name[1:]),
    )


def collect(work, root, *, verify_existing=True):
    """Archive complete, validated outer paths. Ignore unfinished sets of knots."""
    work, out = Path(work), Path(root) / "outer"
    tasks = list(approach.paths())
    original = {(case[2], case[1]) for case in approach.datasets()}
    for folder in _mesh_folders(work):
        mesh = int(folder.name[1:])
        for task in tasks:
            name = task[0]
            if (name, mesh) in original:
                # Cold bootstraps share the work tree with the warm refinements.
                continue
            if (out / folder.name / name / "surface.json").exists():
                if verify_existing:
                    refined_pw.verify(task, mesh, out)
                continue
            logs = [folder / name / f"{k:02d}" / "pw.log" for k, _ in refined_pw.direct(task)]
            if all(p.is_file() and "JOB DONE." in p.read_text() for p in logs):
                refined_pw.archive(task, mesh, work, out)
                refined_pw.verify(task, mesh, out)


def surfaces(root, *, verify=False):
    """Check geometry, energy accounting, base fingerprints and mesh continuity."""
    root = Path(root)
    records = defaultdict(dict)
    for case in approach.datasets():
        records[case[2]][case[1]] = inner.load_path(BASE, OUTER, case, verify=verify)
    folders = _mesh_folders(root / "outer")
    for task in approach.paths():
        name = task[0]
        paths = records[name]
        data, digest = inner_quadrature._source(task, BASE)
        grids = {"base": data}
        for label in GRIDS[1:]:
            src = root / "inner" / label / "periodic" / (name + ".json")
            meta = inner_quadrature._metadata(label, digest)
            if inner_quadrature._complete(src, task, meta):
                grids[label] = json.loads(src.read_bytes())
                inner._check_energies(grids[label], ("paths", 2, *task))
        _series(name, grids)
        for folder in folders:
            if (folder / name).exists():
                mesh = int(folder.name[1:])
                if mesh in paths:
                    raise ValueError("duplicate outer mesh")
                paths[mesh] = refined_pw.verify(task, mesh, folder.parent)
        _meshes(name, paths)
        for mesh, outer in paths.items():
            for grid, curve in grids.items():
                record = dict(outer, inner=curve)
                inner.Surface(record)
                yield name, mesh, grid, record


def _run(job):
    files, group, cache = job
    rows = channel_stability._batch((files, [r[-1] for r in group], cache))
    plan = study.Plan()
    for table, count in zip(rows, (len(plan.phases_deg), len(plan.temperatures_k)), strict=True):
        stride = len(files) * count
        if len(table) != len(group) * stride:
            raise ValueError("incomplete channel replay")
        for i, row in enumerate(table):
            name, mesh, grid, record = group[i // stride]
            if row["mesh"] != mesh or any(row[k] != v for k, v in inner._identity(record).items()):
                raise ValueError("mismatched electronic trajectory")
            row.update(path=name, quadrature=grid)
    checks = []
    pulses = defaultdict(list)
    for row in rows[0]:
        if row["case"] == LARGEST:
            pulses[row["path"], row["mesh"], row["quadrature"]].append(
                {
                    f: row[f]
                    for f in (
                        "material",
                        "path",
                        "mesh",
                        "quadrature",
                        "phase_deg",
                        "steps",
                        "duration_fs",
                        "positive_work_ev",
                    )
                }
            )
    for name, mesh, label, record in group:
        part = pulses[name, mesh, label]
        if len(part) != len(plan.phases_deg):
            raise ValueError("missing drive for fixed-work comparison")
        for row in window_bound._calculate((record, "direct", nonlinear.Mesh(), part)):
            work = row["positive_work_ev"]
            probability = row["log10_probability_bound"]
            # Increase the allowance from the earlier exterior-only calculation.
            del row["log10_window_bound"], row["max_release_ev"]
            checks.append(
                dict(
                    **row,
                    allowance_ev=interior_report.ALLOWANCE_EV,
                    gain_ceiling=10**probability * interior_report.ALLOWANCE_EV / work,
                )
            )
    return *rows, checks


def _protocol(mode, row):
    return tuple(float(row[k]) for k in (PROTOCOL if mode == "driven" else PROTOCOL[:1]))


def _expected(mode):
    p = study.Plan()
    if mode == "driven":
        return [(p.drive_temperature_k, phase) for phase in p.phases_deg]
    if mode == "thermal":
        return [(t,) for t in p.temperatures_k]
    raise ValueError("unknown mode")


def _cube(mode, rows, cases):
    """Array ordered by outer grid, quadrature, protocol, nuclear case, rate."""
    keys = {}
    for row in rows:
        key = int(row["mesh"]), row["quadrature"], _protocol(mode, row), row["case"]
        if key in keys:
            raise ValueError("duplicate electronic result")
        keys[key] = [float(row[c]) for c in LOGS]
    meshes = sorted({k[0] for k in keys})
    levels = sorted({k[1] for k in keys}, key=GRIDS.index)
    _series("replay", levels)
    _meshes("replay", meshes)
    settings = _expected(mode)
    try:
        x = np.array(
            [
                [[[keys[m, q, s, c] for c in cases] for s in settings] for q in levels]
                for m in meshes
            ]
        )
    except KeyError as e:
        raise ValueError("incomplete fixed-setting comparison") from e
    if len(keys) != x.size // len(RATES) or not np.isfinite(x).all():
        raise ValueError("unexpected or nonfinite electronic result")
    return meshes, levels, x


def _pct(logs, *, span=False):
    diff = np.ptp(logs, axis=0) if span else np.diff(logs, axis=0)
    with np.errstate(over="raise", invalid="raise"):
        return 100 * np.abs(np.expm1(math.log(10.0) * diff))


def _changes(x, labels, base):
    delta = _pct(x)
    for i, a in enumerate(delta):
        yield dict(
            **base,
            prior=labels[i],
            current=labels[i + 1],
            **channel_stability._metrics(a, "change"),
            passed=bool(a.max() < LIMIT_PCT),
        )


def _status(x):
    tail = _pct(x)[-WINDOW:]
    if len(tail) < WINDOW:
        return "insufficient"
    return "stable" if tail.max() < LIMIT_PCT else "unstable"


def _max(x):
    return float(x.max()) if x.size else None


def compare(mode, rows, cases):
    """Assess both axes at the finest available level of the other axis."""
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["path"]].append(row)
    summary, steps, spans = [], [], []
    for name, table in sorted(grouped.items()):
        meshes, levels, x = _cube(mode, table, cases)
        base = dict(material=table[0]["material"], path=name, mode=mode)
        # Max-min is taken *before* any aggregation over phases or temperatures.
        for scope, y in (("all", x), ("latest", x[-1:, -1:])):
            spread = _pct(np.moveaxis(y, 3, 0), span=True)
            spans.append(dict(**base, scope=scope, **channel_stability._metrics(spread, "span")))
        for axis, labels, values, fixed in (
            ("outer", meshes, x[:, -1], levels[-1]),
            ("inner", levels, x[-1], meshes[-1]),
        ):
            info = dict(**base, axis=axis, fixed=fixed)
            steps.extend(_changes(values, labels, info))
            tail = values[-(WINDOW + 1) :]
            delta = _pct(tail)
            summary.append(
                dict(
                    **info,
                    current=labels[-1],
                    increases=len(labels) - 1,
                    max_recent_pct=_max(delta),
                    total_recent_pct=_max(delta[..., -1]),
                    j0_n_recent_pct=_max(delta[..., RATES.index("j0_n")]),
                    recent_span_pct=_max(_pct(tail, span=True)) if len(delta) else None,
                    status=_status(values),
                )
            )
    return summary, steps, spans


def coverage(paths, summary):
    """Require both drive and thermal tests for *every* bond and strain."""
    groups = defaultdict(dict)
    for row in summary:
        group = groups[row["material"], row["axis"]]
        key = row["path"], row["mode"]
        if key in group:
            raise ValueError("duplicate path status")
        group[key] = row
    result = []
    for material, names in sorted(paths.items()):
        record = dict(material=material, paths=len(names))
        statuses = []
        for axis in ("inner", "outer"):
            group = groups.pop((material, axis), {})
            if group.keys() != {(n, m) for n in names for m in MODES}:
                raise ValueError("incomplete crystal coverage")
            complete = [n for n in names if all(group[n, m]["increases"] >= WINDOW for m in MODES)]
            stable = [n for n in complete if all(group[n, m]["status"] == "stable" for m in MODES)]
            status = (
                "stable"
                if len(stable) == len(names)
                else ("unstable" if len(stable) < len(complete) else "insufficient")
            )
            statuses.append(status)
            record.update(
                {
                    axis + "_min_increases": min(r["increases"] for r in group.values()),
                    axis + "_max_increases": max(r["increases"] for r in group.values()),
                    axis + "_stable_paths": len(stable),
                    axis + "_max_recent_pct": max(
                        (v for r in group.values() if (v := r["max_recent_pct"]) is not None),
                        default=None,
                    ),
                    axis + "_status": status,
                }
            )
        record["both_stable"] = all(s == "stable" for s in statuses)
        result.append(record)
    if groups:
        raise ValueError("unexpected path status")
    return result


def _leaders(rows, releases):
    """Keep both common-grid and latest-per-path selections visible."""
    by_material = defaultdict(list)
    for row in rows:
        by_material[row["material"]].append(row)
    for material, table in sorted(by_material.items()):
        available = defaultdict(set)
        for r in table:
            available[r["path"]].add((int(r["mesh"]), GRIDS.index(r["quadrature"])))
        common = max(set.intersection(*available.values()))
        for strategy in ("common", "latest"):
            good = [
                r
                for r in table
                if (int(r["mesh"]), GRIDS.index(r["quadrature"]))
                == (common if strategy == "common" else max(available[r["path"]]))
            ]
            leader = max(
                (r for r in good if r["case"] == LARGEST), key=lambda r: float(r["log10_gain"])
            )
            rates = dict(zip(RATES, (10.0 ** float(leader[c]) for c in LOGS), strict=True))
            duration = float(leader["duration_fs"]) * 1e-15
            work = float(leader["positive_work_ev"])
            energy = (
                sum(q * rates[c] for q, c in zip(releases, ("p", "n"), strict=True))
                * 1e6
                * duration
            )
            gain = 10.0 ** float(leader["log10_gain"])
            if not (
                math.isclose(sum(rates[c] for c in RATES[:6]), rates["rate"], rel_tol=1e-10)
                and math.isclose(energy / work, gain, rel_tol=1e-10)
                and 0 < gain < math.inf
            ):
                raise ArithmeticError("inconsistent channel sum or energy accounting")
            yield dict(
                selection=strategy,
                material=material,
                path=leader["path"],
                mesh=leader["mesh"],
                quadrature=leader["quadrature"],
                phase_deg=leader["phase_deg"],
                duration_fs=leader["duration_fs"],
                **{c + "_s": v for c, v in rates.items()},
                positive_work_ev=work,
                output_ev=energy,
                gain=gain,
                max_gain_any_basis=10.0 ** max(float(r["log10_gain"]) for r in good),
            )


def _rate_version(models):
    """Fingerprint the full calculation once per replay, including all paired responses."""
    source = Path(__file__).parent
    code = sorted(f for f in source.iterdir() if f.suffix in (".py", ".cpp", ".hpp", ".json"))
    hashes = []
    for path in [*code, *models, models[0].parent / "convergence.csv"]:
        with path.open("rb") as stream:
            hashes.append((path.name, hashlib.file_digest(stream, "sha256").hexdigest()))
    settings = (
        sys.version,
        sys.platform,
        platform.machine(),
        np.__version__,
        scipy.__version__,
        asdict(study.Plan()),
        asdict(nonlinear.Mesh()),
        interior_report.ALLOWANCE_EV,
        hashes,
    )
    return hashlib.sha256(json.dumps(settings, sort_keys=True, allow_nan=False).encode()).digest()


def _rate_path(directory, version, item):
    # Hash path, mesh, quadrature and the full validated inner/outer record.
    data = json.dumps(item, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return directory / (hashlib.sha256(version + data).hexdigest() + ".rates")


def _save_rates(path, tables):
    # Keep insertion order for byte-identical CSV headers. JSON floats round-trip
    # without a decimal precision cut. Bind the data to the input key as well.
    raw = json.dumps(tables, separators=(",", ":"), allow_nan=False).encode()
    payload = zlib.compress(raw, level=1)
    checksum = hashlib.sha256(path.stem.encode() + payload).digest()
    with TemporaryDirectory(dir=path.parent) as directory:
        tmp = Path(directory) / path.name
        tmp.write_bytes(checksum + payload)
        tmp.replace(path)


def _load_rates(path, item, sizes):
    data = path.read_bytes()
    payload = data[32:]
    if hashlib.sha256(path.stem.encode() + payload).digest() != data[:32]:
        raise ValueError(f"rate cache checksum mismatch at {path}")
    tables = json.loads(zlib.decompress(payload))
    name, mesh, label, record = item
    if tuple(map(len, tables)) != sizes or any(
        (r["path"], r["mesh"], r["quadrature"], r["material"])
        != (name, mesh, label, record["material"])
        for table in tables
        for r in table
    ):
        raise ValueError(f"incomplete or mismatched rate cache at {path}")
    return tables


def _fill_rates(job):
    models, group, cache, sizes = job
    tables = _run((models, [item for item, _ in group], cache))
    if tuple(map(len, tables)) != tuple(len(group) * size for size in sizes):
        raise ValueError("incomplete rate replay")
    for i, (_, path) in enumerate(group):
        rows = [t[i * n : (i + 1) * n] for t, n in zip(tables, sizes, strict=True)]
        _save_rates(path, rows)


def _incremental(models, records, cache, jobs):
    """Checkpoint small groups and transfer no large result tables between processes."""
    directory = cache / "rates"
    directory.mkdir(exist_ok=True)
    version = _rate_version(models)
    phases = len(_expected("driven"))
    sizes = (len(models) * phases, len(models) * len(_expected("thermal")), phases)
    batches, missing = [], []
    for item in records:
        path = _rate_path(directory, version, item)
        if path.exists():
            batches.append(_load_rates(path, item, sizes))
        else:
            missing.append((item, path))
    if missing:
        # Amortize loading the nuclear models, but limit lost work on interruption.
        size = min(8, math.ceil(len(missing) / jobs))
        groups = [
            (models, missing[i : i + size], cache, sizes) for i in range(0, len(missing), size)
        ]
        inner._map(_fill_rates, groups, min(jobs, len(groups)))
        batches.extend(_load_rates(path, item, sizes) for item, path in missing)
    return batches


def replay(root, cache, jobs=1, *, verify=False, incremental=False):
    root, cache = Path(root), Path(cache)
    cache.mkdir(exist_ok=True, parents=True)
    scattering = root / "nuclear/scattering"
    models = sorted(scattering.glob("*.npz"))
    cases = [f.stem for f in models]
    if set(cases) != refined_nuclear.schedule()[0].keys():
        raise ValueError("incomplete nuclear models")
    records = list(surfaces(root, verify=verify))
    if jobs < 1:
        raise ValueError("positive jobs required")
    if incremental:
        batches = _incremental(models, records, cache, jobs)
    else:
        count = min(jobs, len(records))
        groups = [(models, records[i::count], cache) for i in range(count)]
        batches = inner._map(_run, groups, count)
    checks = sorted(
        (r for batch in batches for r in batch[2]),
        key=lambda r: (r["path"], r["mesh"], GRIDS.index(r["quadrature"]), r["phase_deg"]),
    )
    if any(
        not 0 < float(r[k]) * 1e6 <= interior_report.ALLOWANCE_EV
        for r in _read(scattering / "convergence.csv")
        for k in ("qp_mev", "qn_mev")
    ):
        raise ValueError("product energy outside comparison allowance")
    study.save_csv(root / "ceilings.csv", checks)
    paths = defaultdict(set)
    for name, _, _, record in records:
        paths[record["material"]].add(name)
    reports = {"paths": [], "steps": [], "nuclear_spans": []}
    for j, mode in enumerate(MODES):
        rows = [r for b in batches for r in b[j]]
        rows.sort(
            key=lambda r: (
                r["path"],
                r["mesh"],
                GRIDS.index(r["quadrature"]),
                r["case"],
                _protocol(mode, r),
            )
        )
        study.save_csv(root / (mode + ".csv"), rows)
        for target, data in zip(reports.values(), compare(mode, rows, cases), strict=True):
            target.extend(data)
        if mode == "driven":
            entry = next(r for r in _read(scattering / "convergence.csv") if r["case"] == LARGEST)
            releases = tuple(float(entry[f"q{c}_mev"]) for c in ("p", "n"))
            study.save_csv(root / "leaders.csv", list(_leaders(rows, releases)))
    reports["coverage"] = coverage(paths, reports["paths"])
    for name, data in reports.items():
        if data:
            study.save_csv(root / (name + ".csv"), data)
    return reports


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--work", type=Path, help="also collect completed plane-wave calculations")
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--incremental", action="store_true", help="cache rates per surface")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    if args.work:
        collect(args.work, args.root)
    replay(args.root, args.cache, args.jobs, verify=args.verify, incremental=args.incremental)


if __name__ == "__main__":
    main()
