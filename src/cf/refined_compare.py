"""Track the fixed-setting spread on both the old and extended nuclear scans."""

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from . import channel_stability, plateau_study, refined_nuclear, refined_replay, study
from .thermal_stability import KEY, LOGS, RATES

HISTORY = refined_nuclear.BASELINE.parent


def _table(mode, rows, cases):
    keys = defaultdict(dict)
    for row in rows:
        if row.get("quadrature", "base") != "base":
            continue
        k = tuple(str(row[f]) for f in KEY) + refined_replay._protocol(mode, row)
        c = row["case"]
        if c in keys[k]:
            raise ValueError("duplicated nuclear setting")
        keys[k][c] = [float(row[f]) for f in LOGS]
    if not keys or any(set(v) != set(cases) for v in keys.values()):
        raise ValueError("incomplete nuclear comparison")
    return keys


def compare(mode, previous, current):
    """Keep exactly the original 45 electronic paths for this historical comparison."""
    old = _table(mode, previous, plateau_study.schedule()[0])
    new = _table(mode, current, refined_nuclear.schedule()[0])
    if not old.keys() <= new.keys():
        raise ValueError("missing historical electronic path")
    results = defaultdict(dict)
    for k, reference in old.items():
        updated = new[k]
        for c in reference.keys() & updated.keys():
            if not np.allclose(reference[c], updated[c], atol=1e-9, rtol=0):
                raise ArithmeticError(f"retained solution disagrees: {k}, {c}")
        for scan, group in (
            ("previous", reference),
            ("refined", updated),
            ("union", reference | updated),
        ):
            labels = sorted(group)
            rates = np.array([group[label] for label in labels])
            if not np.all(np.isfinite(rates)):
                raise ValueError("nonfinite rate")
            spread = refined_replay._pct(rates, span=True)
            for i, channel in enumerate(RATES):
                record = results[k[0], scan, channel]
                if not record or record["span_pct"] < spread[i]:
                    record.update(
                        material=k[0],
                        mode=mode,
                        scan=scan,
                        cases=len(labels),
                        channel=channel,
                        span_pct=spread[i],
                        low=labels[rates[:, i].argmin()],
                        high=labels[rates[:, i].argmax()],
                        strain=k[1],
                        bond=k[2],
                        mesh=k[3],
                        temperature_k=k[len(KEY)],
                        phase_deg=k[-1] if mode == "driven" else None,
                    )
    return list(results.values())


def report(root):
    schedules = defaultdict(list)
    for entry in refined_nuclear.schedule()[1]:
        schedules[entry["series"]].append((entry["size"], entry["case"]))
    changes, history, summary = [], [], []
    for mode, name in (("driven", "channel_driven"), ("thermal", "thermal_variations")):
        rows = refined_replay._read(root / f"{mode}.csv")
        previous = refined_replay._read(HISTORY / f"{name}.csv")
        history.extend(compare(mode, previous, rows))
        # Make the quadrature part of the key for the existing stability reducer.
        stats, steps = channel_stability.summarize(
            mode, [dict(r, variant=r["variant"] + "/" + r["quadrature"]) for r in rows], schedules
        )
        summary.extend(stats)
        changes.extend(steps)
    for filename, rows in (
        ("history", history),
        ("sequences", summary),
        ("changes", changes),
    ):
        study.save_csv(root / "nuclear" / f"{filename}.csv", rows)
    return summary, changes, history


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    report(parser.parse_args(argv).root)


if __name__ == "__main__":
    main()
