"""Estimate how much the hydrogen pseudopotential shifts each published gain.

The isolated D₂ comparison in results/nonlinear/molecule gives the energy an
all-electron calculation adds to the pseudopotential curve between 0.20 and
1.50 Å. Add that shift to the latest outer surface of every path and repeat the
rates on the largest nuclear basis. A molecule is not a crystal, so this is
a scale for the error. It is not a correction. See docs/refined.md.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

from cf import channel_stability, hydrogen_check, refined_replay, study


def shifted(record, shift):
    """Add the molecular energy and slope at each outer knot. Leave the inputs unchanged."""
    points = [
        dict(
            p,
            delta_ev=p["delta_ev"] + float(shift(p["r_a"])),
            gradient_ev_a=p["gradient_ev_a"] + float(shift(p["r_a"], 1)),
        )
        for p in record["points"]
    ]
    return dict(record, points=points)


def compare(job):
    root, molecule, name, mesh, record = job
    model = Path(root) / "nuclear/scattering" / (refined_replay.LARGEST + ".npz")
    pair = [record, shifted(record, hydrogen_check.correction(molecule))]
    with TemporaryDirectory() as cache:
        driven, thermal = channel_stability._batch(([model], pair, Path(cache)))
    n, m = len(driven) // 2, len(thermal) // 2
    gains = [max(10 ** r["log10_gain"] for r in part) for part in (driven[:n], driven[n:])]
    ratios = [
        10 ** (b["log10_rate_s"] - a["log10_rate_s"])
        for table, k in ((driven, n), (thermal, m))
        for a, b in zip(table[:k], table[k:], strict=True)
    ]
    return dict(
        material=record["material"],
        path=name,
        mesh=mesh,
        gain=gains[0],
        shifted_gain=gains[1],
        gain_ratio=gains[1] / gains[0],
        min_rate_ratio=min(ratios),
        max_rate_ratio=max(ratios),
    )


def run(root, molecule, jobs=1, names=None):
    latest = {}
    for name, mesh, grid, record in refined_replay.surfaces(root):
        if grid == "finest" and (names is None or name in names):
            latest[name] = max(latest.get(name, (0, None)), (mesh, record), key=lambda x: x[0])
    tasks = [(root, molecule, name, *latest[name]) for name in sorted(latest)]
    if jobs == 1:
        return list(map(compare, tasks))
    with ProcessPoolExecutor(jobs) as pool:
        return list(pool.map(compare, tasks))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("results/refined"))
    parser.add_argument("--molecule", type=Path, default=Path("results/nonlinear/molecule"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    study.save_csv(args.out, run(args.root, args.molecule, args.jobs))
