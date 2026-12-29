"""Compare the new reference with the earlier 33 fm joint solution at identical settings."""

import argparse
import math
from pathlib import Path

from . import approach, channel_stability, inner, study
from .inner_figure import _read
from .thermal_stability import KEY, LOGS, RATES


def _compare(source, mode, values, old):
    fields = KEY + ("temperature_k",) + (("phase_deg",) if mode == "driven" else ())

    def index(name):
        group = [r for r in values if r["case"] == name]
        data = {tuple(r[f] for f in fields): r for r in group}
        if not data or len(data) != len(group):
            raise ValueError("missing or duplicated reference")
        return data

    before, after = index(old), index("primary")
    if before.keys() != after.keys():
        raise ValueError("different crystal grids")
    original = _read(source / "joint_precision.csv")
    controls = {tuple(r[f] for f in fields): r for r in original if r["mode"] == mode}
    if len(controls) != len(before):
        raise ValueError("incomplete previous reference")
    for setting, a in before.items():
        b = after[setting]
        control = controls[tuple(map(str, setting))]
        field = "log10_events" if mode == "driven" else "log10_rate_s"
        if not math.isclose(10 ** a[field], float(control["total"]), rel_tol=1e-9):
            raise ArithmeticError("previous total differs from 50-digit readout")
        if mode == "driven":
            if any(a[k] != b[k] for k in ("duration_fs", "positive_work_ev")):
                raise ArithmeticError("changed pulse budget")
            if not math.isclose(10 ** a["log10_gain"], float(control["gain"]), rel_tol=1e-9):
                raise ArithmeticError("previous gain differs from 50-digit readout")
        row = dict(
            **{k: a[k] for k in KEY},
            mode=mode,
            temperature_k=a["temperature_k"],
            phase_deg=a.get("phase_deg", ""),
            previous=old,
            reference="primary",
        )
        for c, key in zip(RATES, LOGS, strict=True):
            row["previous_" + c + "_s"] = 10 ** a[key]
            row["reference_" + c + "_s"] = 10 ** b[key]
            row[c + "_change_pct"] = 100 * math.expm1(math.log(10) * (b[key] - a[key]))
        yield row


def compare(
    root, cache, previous, *, electronic=Path("results/inner"), outer=Path("results/nonlinear")
):
    names = {r["case"] for r in _read(previous / "joint.csv")}
    if len(names) != 1 or "primary" in names:
        raise ValueError("need a unique previous joint result")
    name = names.pop()
    files = [
        previous / "expanded/scattering" / (name + ".npz"),
        root / "expanded/scattering/primary.npz",
    ]
    records = [inner.load_path(electronic, outer, task) for task in approach.datasets()]
    driven, thermal = channel_stability._batch((files, records, cache))
    rows = [
        r
        for mode, data in (("driven", driven), ("thermal", thermal))
        for r in _compare(previous / "expanded", mode, data, name)
    ]
    study.save_csv(root / "previous.csv", rows)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--previous", type=Path, default=Path("results/interior"))
    rows = compare(**vars(parser.parse_args(argv)))
    for c in RATES:
        x = [r[c + "_change_pct"] for r in rows]
        print(c, min(x), max(x))


if __name__ == "__main__":
    main()
