"""Compare independent periodic controls with the archived short-range potential."""

import argparse
import json
from pathlib import Path

from . import approach, inner, inner_dft, qe, study


def compare(source, outer):
    """Compare energy differences relative to 0.20 Å for each numerical check."""
    source = Path(source)
    tasks = {t[2]: t for t in approach.datasets() if t[0] == "paths"}
    for mode in ("reverse", "basis", "radial", "grid", "corner"):
        for name, cell, strain, pair, _ in inner_dft.selections(mode):
            data = json.loads((source / "checks" / f"{mode}-{name}.json").read_text())
            if (data["material"], data["strain"], data["pair"]) != (cell.name, strain, list(pair)):
                raise ValueError(f"wrong control geometry for {name}")
            inner._check_energies(
                data, tasks[name], kpoint="corner" if mode == "corner" else "Gamma"
            )
            if (data["extended"], data["fine"]) != (mode in ("basis", "radial"), mode == "grid"):
                raise ValueError(f"wrong control settings for {mode} on {name}")
            record = inner.load_path(source, outer, tasks[name])
            extra_orbitals = {"basis": 18, "radial": 65}.get(mode, 0)
            if data["nao"] != record["inner"]["nao"] + extra_orbitals:
                raise ValueError(f"wrong orbital count for {mode} on {name}")
            ref = inner.Surface(record)
            samples = {p["r_a"]: p["finite_ha"] for p in data["points"]}
            expected = {
                "reverse": inner_dft.REVERSE_RADII,
                "corner": (0.0, 0.1, 0.2),
            }.get(mode, inner_dft.CONTROL_RADII)
            if len(samples) != len(data["points"]) or tuple(samples) != expected:
                raise ValueError("missing or invalid control radii")
            for r, f in samples.items():
                if r > 0.2:
                    continue
                baseline = float(ref.finite(r) - ref.finite(0.2))
                control = qe.HA_EV * (f - samples[0.2])
                yield dict(
                    material=cell.name,
                    check=mode,
                    r_a=r,
                    direct_change_ev=baseline,
                    control_change_ev=control,
                    difference_ev=control - baseline,
                )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("results/inner"))
    parser.add_argument("--outer", type=Path, default=Path("results/nonlinear"))
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    study.save_csv(args.out / "checks.csv", list(compare(args.source, args.outer)))


if __name__ == "__main__":
    main()
