"""Compare the best drive for each material across the direct nuclear solutions."""

import argparse
import math
from collections import defaultdict
from pathlib import Path

from . import dynamics, study, window_bound
from .inner_figure import _read
from .resolved_compare import KEY, LIMIT_PCT, WINDOW


def gains(root):
    data = Path(root) / "expanded"
    rows = _read(data / "variations.csv")
    leaders = _read(data / "leaders.csv")
    manifest = _read(data / "scattering/convergence.csv")
    cases = {r["case"] for r in manifest}
    mesh = defaultdict(int)

    def path(r):
        return r["material"], r["strain"], r["bond"]

    for r in rows:
        k = path(r)
        mesh[k] = max(mesh[k], int(r["mesh"]))
    peak = defaultdict(dict)
    seen = defaultdict(set)
    for r in rows:
        if r["variant"] != "direct" or r["case"] not in cases:
            raise ValueError("unexpected drive or nuclear input")
        if int(r["mesh"]) != mesh[path(r)]:
            continue
        group = peak[r["material"]]
        case = r["case"]
        x = float(r["log10_gain"])
        key = (*path(r), r["phase_deg"])
        if not math.isfinite(x) or key in seen[case]:
            raise ValueError("nonfinite or repeated drive")
        seen[case].add(key)
        group[case] = max(group.get(case, -math.inf), x)
    if (
        seen.keys() != cases
        or "primary" not in cases
        or any(keys != seen["primary"] for keys in seen.values())
    ):
        raise ValueError("incomplete comparison on the finest grids")
    if len(peak) != len(leaders) or {r["material"] for r in leaders} != peak.keys():
        raise ValueError("incomplete crystal inventory")
    out = []
    for r in leaders:
        name = r["material"]
        best = peak[name]
        if abs(best["primary"] - float(r["log10_gain"])) > 1e-10:
            raise ArithmeticError("reference leader mismatch")
        lo = min(best, key=best.get)
        hi = max(best, key=best.get)
        work = float(r["positive_work_ev"])
        events = 10 ** float(r["log10_events"])
        duration = float(r["duration_fs"])
        out.append(
            dict(
                material=name,
                solutions=len(best),
                reference_rate_per_pair_s=events / (duration * 1e-15),
                reference_gain=10 ** best["primary"],
                reference_work_ev=work,
                reference_output_ev=10 ** best["primary"] * work,
                minimum_best_gain=10 ** best[lo],
                minimum_case=lo,
                maximum_best_gain=10 ** best[hi],
                maximum_case=hi,
                breakeven_solutions=sum(x >= 0 for x in best.values()),
            )
        )
    return out


# The least bound small deuteron bases give a release above 4.1 MeV.
# Apply a common upper allowance to all the calculated product channels.
ALLOWANCE_EV = 4.5e6


def ceilings(root, reference):
    """Re-evaluate the finite-time inequality with the same tail norms and work."""
    data = Path(root) / "expanded"
    for row in _read(data / "scattering/convergence.csv"):
        for k in ("qp_mev", "qn_mev"):
            if not 0 < float(row[k]) * 1e6 <= ALLOWANCE_EV:
                raise ValueError("energy release outside the comparison budget")
    ref = _read(Path(reference))
    pulses = {
        (ds, index): row
        for ds in ("driven", "refinement")
        for index, row in enumerate(_read(data / (ds + ".csv")), 1)
    }
    fields = (
        "material",
        "strain",
        "bond",
        "mesh",
        "variant",
        "levels",
        "dx_a",
        "steps",
        "temperature_k",
        "phase_deg",
        "duration_fs",
        "positive_work_ev",
    )
    finest = defaultdict(int)
    for r in pulses.values():
        key = r["material"], r["strain"], r["bond"]
        finest[key] = max(finest[key], int(r["mesh"]))
    drive = dynamics.Drive()
    cycles = 2 * drive.cycles + drive.gap + drive.ringdown
    out = []
    for r in ref:
        row = pulses.pop((r["dataset"], int(r["row_id"])), None)
        if row is None or any(
            row[k] != r[k]
            if k in ("material", "variant", "bond")
            else not math.isclose(float(row[k]), float(r[k]), rel_tol=1e-8)
            for k in fields
        ):
            raise ValueError("unmatched drive budget or schedule")
        if not (
            int(r["segments"]) == 2 * cycles * int(row["steps"])
            and math.isfinite(float(r["log10_tail_norm"]))
            and float(r["barrier_margin_ev"]) > 0
            and float(r["radius_fm"]) == window_bound.RADIUS_FM
            and float(r["sample_fm"]) == window_bound.SAMPLE_FM
        ):
            raise ValueError("incompatible schedule, barrier check or cut radius")
        work = float(row["positive_work_ev"])
        p = window_bound.estimate(
            float(r["log10_tail_norm"]), int(r["segments"]), float(row["duration_fs"]), work
        )["log10_probability_bound"]
        key = row["material"], row["strain"], row["bond"]
        out.append(
            dict(
                dataset=r["dataset"],
                row_id=int(r["row_id"]),
                **{k: row[k] for k in fields},
                finest_direct=row["variant"] == "direct" and int(row["mesh"]) == finest[key],
                log10_probability_bound=p,
                allowance_ev=ALLOWANCE_EV,
                gain_ceiling=10**p * ALLOWANCE_EV / work,
            )
        )
    if pulses:
        raise ValueError("incomplete drive comparison")
    return out


def joint(root):
    """Test independent changes around one common point on the largest grid."""
    root = Path(root)
    data = root / "expanded"
    scans = ("join", "open", "closed", "compact", "deuteron", "trimers")
    keys = {s + "_joint" for s in scans}
    driven = defaultdict(dict)
    for row in _read(root / "crystals.csv"):
        if row["series"] in keys:
            driven[row["material"]][row["series"]] = row
    thermal = defaultdict(list)
    for r in _read(data / "thermal_steps.csv"):
        if r["series"] in keys:
            thermal[r["material"], r["series"]].append(r)
    budgets = {tuple(r[k] for k in KEY): r for r in _read(data / "driven.csv")}
    if set(driven) != {r["material"] for r in _read(data / "leaders.csv")}:
        raise ValueError("missing joint scan by crystal")
    out = []
    for material, runs in driven.items():
        if runs.keys() != keys:
            raise ValueError("missing scan in joint convergence test")
        ref = runs["join_joint"]
        pulse = budgets[tuple(ref[k] for k in KEY)]
        work = float(pulse["positive_work_ev"])
        duration = float(pulse["duration_fs"])
        gain = 10 ** float(ref["preferred_log10_gain"])
        count = 10 ** float(ref["preferred_log10_events"])
        record = dict(
            material=material,
            case=ref["final"],
            strain=ref["strain"],
            bond=ref["bond"],
            mesh=ref["mesh"],
            phase_deg=ref["phase_deg"],
            duration_fs=duration,
            events=count,
            rate_per_pair_s=count / (duration * 1e-15),
            work_ev=work,
            output_ev=gain * work,
            gain=gain,
        )
        passed = []
        thermal_totals = []
        for name in scans:
            r = runs[name + "_joint"]
            tail = sorted(thermal[material, r["series"]], key=lambda u: int(u["size"]))[-WINDOW:]
            if len(tail) != WINDOW or tail[-1]["case"] != r["final"]:
                raise ValueError("inconsistent thermal scan")
            t = tail[-1]
            thermal_totals.extend(float(u["max_rate_change_pct"]) for u in tail)
            # Closed widths start at the common point. The other scans end there.
            if name != "closed" and r["final"] != ref["final"]:
                raise ValueError("inconsistent joint scan endpoint")
            if min(int(r["tested"]), int(t["tested"])) != WINDOW:
                raise ValueError("incomplete joint stability window")
            record[name + "_driven_pct"] = float(r["max_change_pct"])
            record[name + "_thermal_pct"] = float(t["window_max_change_pct"])
            passed.append(r["status"] == t["status"] == "stable")
        # A stable sum can hide opposite changes or a moving small channel.
        # Keep the full channel test even if both summed rates are stable.
        driven_total = max(float(r["max_events_change_pct"]) for r in runs.values())
        record["max_driven_rate_pct"] = driven_total
        record["max_thermal_rate_pct"] = max(thermal_totals)
        record["max_gain_pct"] = max(float(r["max_gain_change_pct"]) for r in runs.values())
        record["total_rates_stable"] = max(driven_total, max(thermal_totals)) < LIMIT_PCT
        record["passed_scans"] = sum(passed)
        record["all_scans_stable"] = all(passed)
        out.append(record)
    return sorted(out, key=lambda r: -r["gain"])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--reference", type=Path, default=Path("results/nuclear/window_bound.csv"))
    args = parser.parse_args(argv)
    study.save_csv(args.root / "gains.csv", gains(args.root))
    study.save_csv(args.root / "ceilings.csv", ceilings(args.root, args.reference))
    study.save_csv(args.root / "joint.csv", joint(args.root))


if __name__ == "__main__":
    main()
