"""Static intraband response inferred from spin-degenerate Kohn–Sham bands."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from threadpoolctl import threadpool_limits

from . import pair, qe
from .study import Plan, save_csv, save_json, structure_set


def fermi_response(bands_ev, weights_with_spin, electrons, sigma_ev, volume_a3):
    """Fixed-band derivative dN/dμ evaluated at the charge-neutral chemical potential.

    The weights already include spin multiplicity. The derivative is the static
    long-wave limit before enforcing neutrality on a strictly uniform shift.
    """
    e = np.asarray(bands_ev, dtype=float)
    w = np.asarray(weights_with_spin, dtype=float)
    if (
        e.ndim != 2
        or not e.size
        or w.shape != (len(e),)
        or not np.isfinite(e).all()
        or np.any(w <= 0)
        or not math.isclose(float(w.sum()), 2.0, abs_tol=1e-9)
        or not 0 < electrons < 2 * e.shape[1]
        or min(sigma_ev, volume_a3) <= 0
        or not np.isfinite([sigma_ev, volume_a3]).all()
    ):
        raise ValueError("expected positive smearing, volume and spin-counted band weights")

    def number(mu):
        return float(w @ expit((mu - e) / sigma_ev).sum(axis=1))

    mu = brentq(
        lambda x: number(x) - electrons,
        e.min() - 64 * sigma_ev,
        e.max() + 64 * sigma_ev,
        xtol=1.0e-13,
    )
    t = (mu - e) / sigma_ev
    derivative = float(w @ (expit(t) * expit(-t)).sum(axis=1)) / sigma_ev
    if derivative <= 0:
        raise ValueError("metallic DOS approximation requires a finite positive derivative")
    dos = derivative / volume_a3
    # Independently difference the electron count on either side of neutrality.
    h = 1.0e-4 * sigma_ev
    finite = (number(mu + h) - number(mu - h)) / (2 * h)
    return dict(
        mu_ev=mu,
        number_error=abs(number(mu) - electrons),
        dos_ev=derivative,
        dos_ev_a3=dos,
        dos_fd_relerr=abs(finite / derivative - 1),
        top_band_population=float(expit(t.min(axis=1)).max()),
        bulk_a=1 / math.sqrt(4 * math.pi * pair._COULOMB * dos),
        kf_inv_a=(3 * math.pi**2 * electrons / volume_a3) ** (1 / 3),
    )


def band_report(data):
    volume = float(abs(np.linalg.det(data["cell_a"])))

    def solve(sigma):
        return fermi_response(
            data["bands_ev"], data["weights_with_spin"], data["electrons"], sigma, volume
        )

    main = solve(data["sigma_ev"])
    deviation = abs(main["mu_ev"] - data["fermi_ev"])
    if deviation > 1e-5 or main["number_error"] > 1e-7 or main["dos_fd_relerr"] > 1e-6:
        raise ValueError("occupation sum, slope or chemical potential inconsistent with DFT")
    return dict(
        material=data["material"],
        strain=data["strain"],
        volume_a3=volume,
        mesh=data["mesh"][0],
        irreducible_k=len(data["bands_ev"]),
        electrons=data["electrons"],
        sigma_ev=data["sigma_ev"],
        mu_deviation_ev=deviation,
        **main,
        frozen_010_a=solve(0.10)["bulk_a"],
        frozen_030_a=solve(0.30)["bulk_a"],
    )


def normalize_ldos(ldos, target):
    """Fix small negative ultrasoft reconstruction lobes and preserve the integrated DOS."""
    raw = np.asarray(ldos, dtype=float)
    if (
        raw.ndim != 3
        or not raw.size
        or not np.isfinite(raw).all()
        or not np.isfinite(target)
        or target <= 0
    ):
        raise ValueError("invalid LDOS grid")
    error = float(abs(raw.mean() / target - 1))
    if error > 2e-4:
        raise ValueError("spatial DOS does not integrate to the band derivative")
    fraction = float(-np.minimum(raw, 0.0).mean() / raw.mean())
    positive = np.maximum(raw, 0.0)
    return positive * (target / positive.mean()), error, fraction


def evaluate(path, crystal, strain):
    from .localfield import screen

    path = Path(path) / qe.name(crystal, strain)
    data = json.loads((path / "bands.json").read_text())
    if (data["material"], data["strain"]) != (crystal.name, strain):
        raise ValueError("mismatched DFT records")
    qe.check_geometry(data, crystal.strained(strain))
    with threadpool_limits(limits=1):
        report = band_report(data)
        with np.load(path / "field.npz", allow_pickle=False) as arrays:
            ldos, err, neg = normalize_ldos(arrays["ldos_ev_a3"], report["dos_ev_a3"])
        local = screen(ldos, data["cell_a"])
    return dict(
        **report,
        negative_ldos_fraction=neg,
        ldos_integral_relerr=err,
        localfield_a=local["localfield_a"],
        cg_iterations=local["iterations"],
        cg_residual=local["residual"],
    )


def cases(fine=False):
    for c in structure_set(Plan()):
        if fine and c.name not in ("PdD", "PdD075", "TiD2"):
            continue
        for strain in (0.0,) if fine else (0.0, -0.02, 0.02):
            yield c, strain


def datasets():
    """The reference k grid, cross-checks, and an additional dense PdD series."""
    for label in ("electronic", "fine", "dense"):
        for c, strain in cases(fine=label == "fine"):
            if label != "dense" or c.name == "PdD":
                yield label, c, strain


METHODS = {
    "bulk": "bulk_a",
    "periodic_ldos": "localfield_a",
    "lindhard": "bulk_a",
    "frozen_010": "frozen_010_a",
    "frozen_030": "frozen_030_a",
}


def run_case(args):
    from functools import partial

    from . import lindhard
    from .study import _scenario

    base, label, c, strain = args
    report = evaluate(Path(base) / label, c, strain)
    thermal = []
    driven = []
    for method, key in METHODS.items():
        length = report[key]
        solver = pair.solve
        if method == "lindhard":
            solver = partial(lindhard.solve, kf_inv_a=report["kf_inv_a"])
        t, d = _scenario((Plan(), c, strain, length), solver=solver)
        for rows, target in ((t, thermal), (d, driven)):
            target.extend(
                dict(dataset=label, method=method, mesh=report["mesh"], **row) for row in rows
            )
    return dict(dataset=label, **report), thermal, driven


def _results(rows):
    best = max(rows, key=lambda x: x["log10_gain"])
    inc = [x for x in rows if x["increment_sign"] > 0]
    if any(r["net_work_ev"] <= 0 for r in rows):
        raise ValueError("nonpositive net work, cannot compute ideal energy recovery")
    return dict(
        count=len(rows),
        parity_count=sum(x["log10_gain"] >= 0 for x in rows),
        best=best,
        best_incremental_log10=max((x["log10_abs_incremental_gain"] for x in inc), default=None),
        max_log10_ideal_recovery=max(
            x["log10_gain"] + math.log10(x["input_ev"] / x["net_work_ev"]) for x in rows
        ),
        max_log10_basis_bound=max(r["log10_subspace_gain_bound"] for r in rows),
        max_edge=max(r["max_edge_contact_fraction"] for r in rows),
        max_balance_error_ev=max(r["balance_error_ev"] for r in rows),
    )


def highest_resolution(rows):
    """Prefer the densest mesh at fixed structure and strain, independent of yield."""

    def key(row):
        return row["material"], row["strain"]

    mesh = {}
    for row in rows:
        mesh[key(row)] = max(int(row["mesh"]), mesh.get(key(row), 0))
    return [row for row in rows if int(row["mesh"]) == mesh[key(row)]]


def aggregate(cases_out, output):
    from dataclasses import asdict
    from importlib.metadata import version

    cases_out = list(cases_out)
    response = [r for r, t, d in cases_out]
    thermal = [item for _, t, _ in cases_out for item in t]
    driven = [item for _, _, d in cases_out for item in d]
    out = Path(output)
    out.mkdir(exist_ok=True, parents=True)
    save_csv(out / "response.csv", response)
    save_csv(out / "driven.csv", driven)
    save_csv(out / "leaders.csv", best_per_crystal(driven))
    save_csv(out / "thermal.csv", thermal)
    main = [r for r in driven if r["dataset"] == "electronic"]
    main_resp = [r for r in response if r["dataset"] == "electronic"]
    preferred = highest_resolution(driven)
    cfg = asdict(Plan())
    del cfg["screening_a"]
    summary = {
        "plan_without_trial_lengths": cfg,
        "methods": METHODS,
        "versions": {p: version(p) for p in ("numpy", "scipy", "spglib", "ase")},
        "electronic_cases": len(response),
        "reference_grid_cases": len(main_resp),
        "thermal_rows": len(thermal),
        "max_log10_thermal_w_cm3": max(r["log10_power_w_cm3"] for r in thermal),
        "bulk_length_range_a": [fn(r["bulk_a"] for r in main_resp) for fn in (min, max)],
        "periodic_length_range_a": [fn(r["localfield_a"] for r in main_resp) for fn in (min, max)],
        "max_cg_residual": max(r["cg_residual"] for r in response),
        "max_dos_integral_error": max(r["ldos_integral_relerr"] for r in response),
        "max_occupation_error": max(r["number_error"] for r in response),
        "max_negative_ldos_fraction": max(r["negative_ldos_fraction"] for r in response),
        "main_by_method": {
            key: _results([r for r in main if r["method"] == key]) for key in METHODS
        },
        "finest_by_method": {
            key: _results([r for r in preferred if r["method"] == key]) for key in METHODS
        },
        "finest_thermal_log10_w_cm3": {
            key: max(
                r["log10_power_w_cm3"] for r in highest_resolution(thermal) if r["method"] == key
            )
            for key in METHODS
        },
        "all_driven_including_checks": _results(driven),
        "scope": "DFT-derived static intraband screening with approximate continuations to contact. No inference of net electricity.",
    }
    save_json(out / "summary.json", summary)
    return summary


def rerun(source, out, jobs=1):
    from concurrent.futures import ProcessPoolExecutor

    work = [(source, label, c, s) for label, c, s in datasets()]
    if jobs == 1:
        return aggregate(map(run_case, work), out)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        return aggregate(pool.map(run_case, work), out)


def best_per_crystal(rows):
    """Report the leading phase for each geometry and response without combining methods."""
    winners = {}
    for row in rows:
        key = (row["dataset"], row["material"], row["method"])
        if key not in winners or row["log10_gain"] > winners[key]["log10_gain"]:
            winners[key] = row
    return list(winners.values())


def refine(source, out):
    """Refine the nuclear calculation for two contrasting structures at fixed electronic inputs."""
    from .crystals import shells
    from .dynamics import Drive, propagate

    targets = {("fine", "PdD075", 0.0), ("electronic", "TiD2_v2_3", -0.02)}
    rows = []
    for label, c, strain in datasets():
        if (label, c.name, strain) not in targets:
            continue
        folder = Path(source) / label / qe.name(c, strain)
        data = json.loads((folder / "bands.json").read_text())
        report = band_report(data)
        d = shells(c.strained(strain))[0].distance_a
        for n, h, steps in [(40, 0.003, 40), (64, 0.0015, 160)]:
            with threadpool_limits(limits=1):
                spectrum = pair.solve(d, c.quantum_mev, report["bulk_a"], levels=n, dx_a=h)
                for phase in Plan().phases_deg:
                    cfg = Drive(steps_per_cycle=steps, phase_deg=phase)
                    values = propagate(spectrum, cfg).summary()
                    rows.append(
                        dict(
                            dataset=label,
                            material=c.name,
                            strain=strain,
                            screening_a=report["bulk_a"],
                            levels=n,
                            dx_a=h,
                            steps_per_cycle=steps,
                            phase_deg=phase,
                            **values,
                        )
                    )
    destination = Path(out)
    destination.mkdir(parents=True, exist_ok=True)
    save_csv(destination / "refinement.csv", rows)
    return rows
