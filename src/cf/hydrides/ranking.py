"""Rank crystals by the undriven pair model and measure how stable the order is.

The scan solves the radial pair model over screening length and vibrational energy.
Finished rows are appended at once, so an interrupted run resumes where it stopped.
All statistics reuse the scan through a smooth interpolation checked by direct solves.
"""

from __future__ import annotations

import argparse
import csv
import math
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.constants import eV
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq
from scipy.stats import kendalltau
from threadpoolctl import threadpool_limits

from .. import molecule, pair, study
from ..crystals import shells
from ..dynamics import FUSION_EV
from . import closest_metal_a, filled_pairs, load, originals

SCREENING_A = (0.2, 0.3, 0.4, 0.5, 0.6)
MODES = 5
TEMPERATURE_K = 300.0
LEVELS, DX_A, CUTOFF_A = 40, 0.003, 4.2
NEGLECT = 1e-6  # largest share of the volume rate that skipped shells may hold
DRAWS, SEED = 20_000, 7
REFINED_CASE = "refined_d13_t16_s42_q40_o20_c9_b224"
FIELDS = (
    "crystal screening_a quantum_mev log10_pair_s log10_volume_s_cm3 shells_solved top_share"
).split()


def structures():
    return originals() | load()


def mode_grid(hydride):
    low, _, high = hydride.modes_mev
    return np.linspace(low, high, MODES)


def rates(crystal, quantum, screening, *, levels=LEVELS, dx_a=DX_A):
    """Return the closest-pair rate and the volume rate at 300 K, both as log10.

    Shells are solved outward. The rate falls with distance, so the pairs left over
    hold less than their number times the last rate. Stop once that is negligible.
    """
    groups = shells(crystal, CUTOFF_A)
    left = sum(g.pairs_per_cell for g in groups)
    terms = []
    for g in groups:
        s = pair.solve(g.distance_a, quantum, screening, levels=levels, dx_a=dx_a)
        rate = pair.thermal_log10_rate(s, TEMPERATURE_K)
        if not terms:
            first, share = rate, study.thermal_tail(s, TEMPERATURE_K)
        terms.append(rate + math.log10(g.pairs_per_cell))
        left -= g.pairs_per_cell
        total = study.logsum10(terms)
        if left <= 0 or rate + math.log10(left) < total + math.log10(NEGLECT):
            break
    per_cm3 = math.log10(1e24 / crystal.atoms.get_volume())
    return first, total + per_cm3, len(terms), share


def _job(item):
    crystal, quantum, screening = item
    with threadpool_limits(limits=1):
        values = rates(crystal, quantum, screening)
    return dict(zip(FIELDS, (crystal.name, screening, quantum, *values), strict=True))


def _read(path):
    with Path(path).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def _key(row):
    return row["crystal"], round(float(row["screening_a"]), 6), round(float(row["quantum_mev"]), 6)


def scan(path, jobs=1):
    """Fill rates.csv, keeping every finished row."""
    path = Path(path)
    done = {_key(r) for r in _read(path)} if path.exists() else set()
    items = [
        (h.crystal, float(q), s)
        for h in structures().values()
        for s in SCREENING_A
        for q in mode_grid(h)
        if (h.name, round(s, 6), round(float(q), 6)) not in done
    ]
    print(f"{len(done)} rows kept, {len(items)} to solve", flush=True)
    if not path.exists():
        path.write_text(",".join(FIELDS) + "\n", encoding="utf-8")
    with (
        path.open("a", encoding="utf-8", newline="") as stream,
        ProcessPoolExecutor(max_workers=jobs) as pool,
    ):
        writer = csv.DictWriter(stream, FIELDS, lineterminator="\n")
        for n, future in enumerate(as_completed([pool.submit(_job, i) for i in items]), 1):
            writer.writerow(future.result())
            stream.flush()
            if n % 50 == 0 or n == len(items):
                print(f"{n}/{len(items)}", flush=True)
    order = {name: i for i, name in enumerate(structures())}
    rows = sorted(_read(path), key=lambda r: (order[r["crystal"]], _key(r)))
    study.save_csv(path, rows)
    return rows


class Surface:
    """log10 rates of one crystal against screening length and vibrational energy."""

    def __init__(self, rows):
        self.modes = np.array(sorted({float(r["quantum_mev"]) for r in rows}))
        self.low, self.high = self.modes[0], self.modes[-1]
        self.middle = float(self.modes[MODES // 2])
        table = {_key(r)[1:]: r for r in rows}
        self._fit = {}
        for name in ("log10_pair_s", "log10_volume_s_cm3"):
            z = [
                [float(table[round(s, 6), round(q, 6)][name]) for q in self.modes]
                for s in SCREENING_A
            ]
            self._fit[name] = RectBivariateSpline(SCREENING_A, self.modes, z, kx=3, ky=3)

    def __call__(self, screening, quantum, name="log10_pair_s"):
        return self._fit[name](screening, quantum, grid=False)


def surfaces(rows):
    return {n: Surface([r for r in rows if r["crystal"] == n]) for n in structures()}


def ranks(values):
    """Rank 1 is the fastest. Rows are draws, columns are crystals."""
    order = np.argsort(-values, axis=1)
    result = np.empty_like(order)
    np.put_along_axis(result, order, np.arange(1, values.shape[1] + 1)[None], axis=1)
    return result


def scenarios(fits, calibrated):
    """Draw screening lengths and vibrational energies under three assumptions.

    shared: one screening length for all crystals. separate: each crystal has its own.
    calibrated: each has its own, inside the range that matches the refined rates.
    """
    rng = np.random.default_rng(SEED)
    n, names = len(fits), list(fits)
    unit = rng.random((DRAWS, n))
    modes = np.array([f.low for f in fits.values()]) + unit * np.array(
        [f.high - f.low for f in fits.values()]
    )
    span = SCREENING_A[0], SCREENING_A[-1]
    lengths = {
        "shared": np.repeat(rng.uniform(*span, (DRAWS, 1)), n, axis=1),
        "separate": rng.uniform(*span, (DRAWS, n)),
        "calibrated": rng.uniform(*calibrated, (DRAWS, n)),
    }
    for scenario, length in lengths.items():
        for measure in ("log10_pair_s", "log10_volume_s_cm3"):
            yield (
                scenario,
                measure,
                np.stack(
                    [fits[m](length[:, i], modes[:, i], measure) for i, m in enumerate(names)],
                    axis=1,
                ),
            )


def _settled(values, groups, level=0.95):
    """Share of crystal pairs whose order holds in at least the given share of draws."""
    members = [i for i, g in enumerate(groups) if g != "pressure"]
    result = []
    for chosen in (range(len(groups)), members):
        wins = [np.mean(values[:, i] > values[:, j]) for i, j in combinations(chosen, 2)]
        result.append(float(np.mean([max(w, 1 - w) >= level for w in wins])))
    return result


def stability(fits, calibrated):
    crystals = structures()
    names = list(fits)
    groups = [crystals[n].group for n in names]
    old = [i for i, g in enumerate(groups) if g == "catalog"]
    now = [i for i, g in enumerate(groups) if g != "pressure"]
    rows, settled = [], []
    for scenario, measure, values in scenarios(fits, calibrated):
        everyone, cold = ranks(values), ranks(values[:, now])
        best = values[:, old].max(axis=1)
        share = _settled(values, groups)
        settled.append(
            dict(scenario=scenario, measure=measure, all_pairs=share[0], ambient_pairs=share[1])
        )
        for i, name in enumerate(names):
            lead = values[:, i] - (best if groups[i] != "catalog" else _rest(values, old, i))
            low, mid, high = np.percentile(everyone[:, i], [5, 50, 95])
            row = dict(
                scenario=scenario,
                measure=measure,
                crystal=name,
                group=groups[i],
                median_log10=float(np.median(values[:, i])),
                rank_low=int(low),
                rank_median=float(mid),
                rank_high=int(high),
                first_share=float(np.mean(everyone[:, i] == 1)),
            )
            if i in now:
                low, mid, high = np.percentile(cold[:, now.index(i)], [5, 50, 95])
                first = float(np.mean(cold[:, now.index(i)] == 1))
            else:
                low = mid = high = first = None
            row.update(
                ambient_rank_low=low and int(low),
                ambient_rank_median=mid and float(mid),
                ambient_rank_high=high and int(high),
                ambient_first_share=first,
                beats_catalog_share=float(np.mean(lead > 0)),
                median_lead=float(np.median(lead)),
            )
            rows.append(row)
    return rows, settled


def _rest(values, old, i):
    return values[:, [j for j in old if j != i]].max(axis=1)


def refined_rates(root):
    """Unstrained 300 K pair rates from the archived electronic-structure study."""
    result = {}
    for r in _read(Path(root) / "thermal.csv"):
        if (
            r["case"] == REFINED_CASE
            and float(r["temperature_k"]) == TEMPERATURE_K
            and float(r["strain"]) == 0
            and r["quadrature"] == "finest"
        ):
            result.setdefault(r["material"], {}).setdefault(int(r["mesh"]), {})[r["bond"]] = float(
                r["log10_rate_s"]
            )
    return result


def _match(fit, target):
    """Screening length at which the cheap model gives the target rate."""
    edges = [float(fit(s, fit.middle)) - target for s in (SCREENING_A[0], SCREENING_A[-1])]
    if edges[0] * edges[1] > 0:
        return None
    return brentq(lambda s: float(fit(s, fit.middle)) - target, SCREENING_A[0], SCREENING_A[-1])


def compare_refined(fits, root):
    """Set the cheap rates beside the refined ones for the seven catalog crystals."""
    refined = refined_rates(root)
    rows = []
    for name in originals():
        finest = max(refined[name])
        # The catalog cells have a single unstrained path each.
        (value,) = refined[name][finest].values()
        fit = fits[name]
        row = dict(crystal=name, mesh=finest, refined_log10_s=value)
        row.update({f"cheap_{s}": float(fit(s, fit.middle)) for s in SCREENING_A})
        row["matching_screening_a"] = _match(fit, value)
        rows.append(row)
    target = np.array([r["refined_log10_s"] for r in rows])
    summary = []
    for s in SCREENING_A:
        cheap = np.array([r[f"cheap_{s}"] for r in rows])
        gap = cheap - target
        same = [
            (cheap[i] - cheap[j]) * (target[i] - target[j]) > 0
            for i, j in combinations(range(len(rows)), 2)
        ]
        summary.append(
            dict(
                screening_a=s,
                kendall_tau=float(kendalltau(cheap, target).statistic),
                same_order=int(sum(same)),
                pairs=len(same),
                mean_offset=float(gap.mean()),
                scatter=float(gap.std()),
                largest_miss=float(np.abs(gap - gap.mean()).max()),
            )
        )
    return rows, summary


def against_refined(fits, calibrated, compared):
    """Set calibrated cheap rates of the added crystals beside the best refined rate."""
    best = max(r["refined_log10_s"] for r in compared)
    crystals = structures()
    rows = []
    for scenario, measure, values in scenarios(fits, calibrated):
        if (scenario, measure) != ("calibrated", "log10_pair_s"):
            continue
        for i, name in enumerate(fits):
            if crystals[name].group == "catalog":
                continue
            low, mid, high = np.percentile(values[:, i], [5, 50, 95]) - best
            rows.append(
                dict(
                    crystal=name,
                    group=crystals[name].group,
                    best_refined_log10_s=best,
                    lead_low=float(low),
                    lead_median=float(mid),
                    lead_high=float(high),
                    faster_share=float(np.mean(values[:, i] > best)),
                )
            )
    return rows


def order_changes(fits):
    """Count crystal pairs that swap between screening lengths at the middle energy."""
    crystals = structures()
    now = [i for i, n in enumerate(fits) if crystals[n].group != "pressure"]
    rows = []
    for a, b in combinations(SCREENING_A, 2):
        x, y = (np.array([float(f(s, f.middle)) for f in fits.values()]) for s in (a, b))
        row = dict(screening_a=a, other_a=b)
        for tag, chosen in (("all", range(len(x))), ("ambient", now)):
            pairs = list(combinations(chosen, 2))
            row[f"{tag}_pairs"] = len(pairs)
            row[f"{tag}_swapped"] = sum((x[i] - x[j]) * (y[i] - y[j]) < 0 for i, j in pairs)
        rows.append(row)
    return rows


def molecule_match():
    """Fit the cheap model to an isolated D2 molecule, whose rate is known independently."""
    s = pair._states(molecule.potential_ev, 0.74, 0.38, 2, 0.001)
    r = np.linspace(0.6, 0.9, 30001)
    distance = float(r[np.argmin(molecule.potential_ev(r))])
    quantum = float(s.energies_ev[1] - s.energies_ev[0]) * 1000
    target = float(s.log10_rates[0])

    def cheap(length):
        states = pair.solve(distance, quantum, length, levels=12, dx_a=0.001)
        return pair.thermal_log10_rate(states, 0) - target

    row = dict(distance_a=distance, quantum_mev=quantum, molecule_log10_s=target)
    row.update({f"cheap_{s}": cheap(s) + target for s in SCREENING_A})
    low, high = 0.05, 5.0
    row["matching_screening_a"] = brentq(cheap, low, high) if cheap(low) * cheap(high) < 0 else None
    return row


def useful_log10(hydride, watts=1.0):
    """Closest-pair rate that would release the given power per cm3."""
    first = shells(hydride.crystal)[0].pairs_per_cell * 1e24 / hydride.crystal.atoms.get_volume()
    return math.log10(watts / (FUSION_EV * eV) / first)


def overview(fits):
    rows = []
    for name, h in structures().items():
        fit, first = fits[name], shells(h.crystal)[0]
        r = h.record
        row = dict(
            crystal=name,
            formula=r.get("formula", name),
            group=h.group,
            pressure_gpa=r.get("pressure_gpa", 0),
            distance_a=first.distance_a,
            published_distance_a=r.get("closest_published_a"),
            closest_metal_a=closest_metal_a(h),
            pairs_cm3=first.pairs_per_cell * 1e24 / h.crystal.atoms.get_volume(),
            filled_pairs_at_least=filled_pairs(h),
            mode_low_mev=h.modes_mev[0],
            mode_mid_mev=h.modes_mev[1],
            mode_high_mev=h.modes_mev[2],
            positions=r.get("positions_basis", "catalog"),
            modes=r.get("mode_basis", "catalog"),
        )
        for measure, tag in (("log10_pair_s", "pair"), ("log10_volume_s_cm3", "volume")):
            for s in SCREENING_A:
                row[f"{tag}_{s}"] = float(fit(s, fit.middle, measure))
        corners = [float(fit(s, q)) for s in (0.2, 0.6) for q in (fit.low, fit.high)]
        row.update(pair_lowest=min(corners), pair_highest=max(corners))
        row["orders_short_of_1w_cm3"] = useful_log10(h) - max(corners)
        rows.append(row)
    return rows


def _fine_job(item):
    with threadpool_limits(limits=1):
        return rates(*item, levels=64, dx_a=0.0015)


def checks(fits, reference, path, jobs=1):
    """Test the interpolation, the numerics and the volume sum against direct solves.

    One random setting per crystal is solved with more levels and half the step. The
    volume rates of the catalog crystals are also compared with the archived main study.
    """
    crystals = structures()
    rng = np.random.default_rng(SEED + 1)
    rows = []

    def add(check, name, measure, s, q, expected):
        used = float(fits[name](s, q, measure))
        rows.append(
            dict(
                check=check,
                crystal=name,
                measure=measure,
                screening_a=s,
                quantum_mev=q,
                used=used,
                expected=expected,
                difference=used - expected,
            )
        )

    for r in _read(reference):
        name = r["material"]
        if name in fits and float(r["strain"]) == 0 and float(r["temperature_k"]) == TEMPERATURE_K:
            add(
                "archived reference scan",
                name,
                "log10_volume_s_cm3",
                float(r["screening_a"]),
                float(r["quantum_mev"]),
                float(r["log10_rate_s_cm3"]),
            )
    settings = [
        (h.crystal, rng.uniform(fits[n].low, fits[n].high), rng.uniform(0.2, 0.6))
        for n, h in crystals.items()
    ]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        waiting = {pool.submit(_fine_job, item): item for item in settings}
        for future in as_completed(waiting):
            crystal, q, s = waiting[future]
            fine = future.result()
            add("finer direct solve", crystal.name, "log10_pair_s", s, q, fine[0])
            add("finer direct solve", crystal.name, "log10_volume_s_cm3", s, q, fine[1])
            study.save_csv(path, rows)
            print("checked", crystal.name, flush=True)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/hydrides"))
    parser.add_argument("--refined", type=Path, default=Path("results/refined"))
    parser.add_argument("--reference", type=Path, default=Path("results/reference/thermal.csv"))
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--skip-checks", action="store_true")
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    fits = surfaces(scan(args.out / "rates.csv", args.jobs))
    compared, summary = compare_refined(fits, args.refined)
    lengths = [r["matching_screening_a"] for r in compared]
    span = min(lengths), max(lengths)
    ranked, settled = stability(fits, span)
    for filename, rows in (
        ("structures", overview(fits)),
        ("stability", ranked),
        ("settled", settled),
        ("refined_match", compared),
        ("refined_order", summary),
        ("molecule", [molecule_match()]),
        ("order_changes", order_changes(fits)),
        ("against_refined", against_refined(fits, span, compared)),
    ):
        study.save_csv(args.out / f"{filename}.csv", rows)
    if not args.skip_checks:
        checks(fits, args.reference, args.out / "checks.csv", args.jobs)


if __name__ == "__main__":
    main()
