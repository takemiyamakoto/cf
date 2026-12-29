"""Report partial rates on the leading pulse and worst changes over all settings."""

import argparse
import math
from pathlib import Path

import numpy as np

from . import channel_stability, interior_report, plateau_study, study
from .inner_figure import _read
from .resolved_compare import LIMIT_PCT
from .tensor_replay import CHANNELS
from .thermal_stability import LOGS, RATES


def _largest_case():
    return [r["case"] for r in plateau_study.schedule()[1] if r["series"] == "combined"][-1]


def rates(source, *, largest=False):
    """Keep the reference drive fixed when evaluating the largest simultaneous basis."""
    leaders = _read(source / "leaders.csv")
    name = _largest_case() if largest else "primary"
    details = next(r for r in _read(source / "scattering/convergence.csv") if r["case"] == name)
    if largest:

        def setting(r):
            return tuple(r[k] for k in (*channel_stability.KEY, "phase_deg", "temperature_k"))

        table = {setting(r): r for r in _read(source / "channel_driven.csv") if r["case"] == name}
        leaders = [table[setting(r)] for r in leaders]
    out = []
    for r in leaders:
        seconds = float(r["duration_fs"]) * 1e-15
        values = [10 ** float(r["log10_" + c]) / seconds for c in CHANNELS]
        total = 10 ** float(r["log10_events"]) / seconds
        if not (0 < total < math.inf and math.isclose(sum(values), total, rel_tol=1e-11)):
            raise ArithmeticError("inconsistent channel sum")
        q = 10 ** float(r["log10_gain"])
        work = float(r["positive_work_ev"])
        output = (
            1e6
            * seconds
            * (
                float(details["qp_mev"]) * sum(values[::2])
                + float(details["qn_mev"]) * sum(values[1::2])
            )
        )
        if not (0 < q < math.inf and math.isclose(work * q, output, rel_tol=1e-11)):
            raise ArithmeticError("inconsistent pulse work")
        out.append(
            dict(
                **{
                    k: r[k]
                    for k in ("material", "strain", "bond", "mesh", "phase_deg", "duration_fs")
                },
                case=name,
                **{c + "_s": v for c, v in zip(CHANNELS, values, strict=True)},
                p_s=sum(values[::2]),
                n_s=sum(values[1::2]),
                rate_s=total,
                events=total * seconds,
                positive_work_ev=work,
                output_ev=output,
                gain=q,
            )
        )
    return out


def changes(source):
    """Compare like settings. Also test the full range, including between different scans."""
    cases, design = plateau_study.schedule()
    scans = {}
    for r in design:
        scans.setdefault(r["series"], []).append((r["size"], r["case"]))
    materials = [r["material"] for r in _read(source / "leaders.csv")]
    if len(set(materials)) != len(materials) or not materials:
        raise ValueError("invalid leader inventory")
    for mode, file in (("driven", "channel_driven"), ("thermal", "thermal_variations")):
        table = _read(source / (file + ".csv"))
        if {r["material"] for r in table} != set(materials):
            raise ValueError("incomplete material list")
        summary, steps = channel_stability.summarize(mode, table, scans)
        for name in materials:
            samples = [r for r in steps if r["material"] == name]
            tests = [r for r in summary if r["material"] == name]
            by_setting = {}
            fields = (*channel_stability.KEY, "temperature_k")
            if mode == "driven":
                fields += ("phase_deg",)
            for r in table:
                if r["material"] == name:
                    key = tuple(r[k] for k in fields)
                    by_setting.setdefault(key, {})[r["case"]] = [float(r[k]) for k in LOGS]
            if any(set(group) != cases.keys() for group in by_setting.values()):
                raise ValueError("unexpected nuclear cases")
            array = np.array([[group[k] for k in cases] for group in by_setting.values()])
            span = 100 * np.expm1(math.log(10) * np.ptp(array, axis=1).max(axis=0))
            ref = list(cases).index(_largest_case())
            delta = 100 * np.abs(np.expm1(math.log(10) * (array - array[:, ref : ref + 1]))).max(
                axis=(0, 1)
            )
            for channel, envelope, difference in zip(RATES, span, delta, strict=True):
                change = "max_" + channel + "_change_pct"
                spread = "max_" + channel + "_span_pct"
                largest = max(samples, key=lambda r: r[change])
                join = max(r[change] for r in samples if r["series"] == "join")
                radius_span = next(r[spread] for r in tests if r["series"] == "join")
                last_three = max(r[change] for r in tests)
                yield dict(
                    material=name,
                    mode=mode,
                    channel=channel,
                    settings=len(by_setting),
                    max_step_pct=largest[change],
                    series=largest["series"],
                    prior_size=largest["prior_size"],
                    size=largest["size"],
                    final_three_max_pct=last_three,
                    radius_step_pct=join,
                    radius_span_pct=radius_span,
                    max_single_scan_span_pct=max(r[spread] for r in tests),
                    all_cases_span_pct=envelope,
                    max_deviation_from_largest_pct=difference,
                    final_three_pass=bool(last_three < LIMIT_PCT),
                    every_step_pass=bool(largest[change] < LIMIT_PCT),
                    radius_span_pass=bool(radius_span < LIMIT_PCT),
                    all_cases_span_pass=bool(envelope < LIMIT_PCT),
                )


def render(root, reference):
    source = root / "expanded"
    tables = {
        "rates": rates(source),
        "largest_rates": rates(source, largest=True),
        "gains": interior_report.gains(root),
        "ceilings": interior_report.ceilings(root, reference),
        "channels": list(changes(source)),
    }
    for table, data in tables.items():
        study.save_csv(root / (table + ".csv"), data)
    return tables


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--reference", type=Path, default=Path("results/nuclear/window_bound.csv"))
    args = parser.parse_args(argv)
    tables = render(args.root, args.reference)
    print("Largest best gain", max(r["maximum_best_gain"] for r in tables["gains"]))
    for k in ("radius_step_pct", "radius_span_pct", "max_step_pct", "all_cases_span_pct"):
        print(k, max(r[k] for r in tables["channels"]))


if __name__ == "__main__":
    main()
