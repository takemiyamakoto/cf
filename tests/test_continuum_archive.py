"""Check the expanded basis inventory, crystal replay and energy accounting."""

import csv
import math
from collections import defaultdict
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import eV, k
from threadpoolctl import threadpool_limits

from cf import (
    approach,
    continuum_study,
    coupled,
    dynamics,
    inner,
    nonlinear,
    nuclear,
    resolved_compare,
    shifted,
    study,
)
from cf import four_body as fb

ROOT = Path(__file__).resolve().parents[1] / "results"
DATA = ROOT / "continuum/expanded"
SCATTERING = DATA / "scattering"
CHANNELS = ("j0_p", "j0_n", "d1_p", "d1_n", "d3_p", "d3_n")
PATH = ("material", "strain", "bond", "mesh", "variant", "levels", "dx_a", "steps")


def rows(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def key(row, *fields):
    return tuple(row[k] for k in (*PATH, *fields))


def inventory(base=DATA):
    records = rows(base / "scattering/convergence.csv")
    info = {r["case"]: r for r in records}
    assert len(info) == len(records)
    return info


def partial(row, suffix=""):
    return np.array([10 ** float(row[f"log10_{name}{suffix}"]) for name in CHANNELS])


def check_log(row, field, value):
    assert float(row[f"log10_{field}"]) == pytest.approx(math.log10(value), abs=1e-9)


def releases(r):
    return np.tile([float(r["qp_mev"]), float(r["qn_mev"])], 3) * 1e6


def test_basis_inventory_and_ranks():
    cases, seq = continuum_study.schedule()
    archive = inventory()
    assert {p.stem for p in SCATTERING.glob("*.npz")} == archive.keys() == cases.keys()
    assert rows(SCATTERING / "sequence.csv") == [dict(r, size=str(r["size"])) for r in seq]
    main = cases["primary"]
    assert (main.compact, main.nd, main.nt) == (1600, 7, 5)
    assert (main.d_excited, main.trimer_excited) == (13, 99)
    diagnostics = rows(SCATTERING / "diagnostics.csv")
    checks = {(r["case"], int(r["J"])): r for r in diagnostics}
    assert len(diagnostics) == len(checks) == 2 * len(cases)
    clusters = defaultdict(list)
    for r in rows(SCATTERING / "clusters.csv"):
        levels = clusters[int(r["nd"]), int(r["nt"]), r["cluster"]]
        assert int(r["state"]) == len(levels)
        levels.append(float(r["energy_mev"]))
    for name, b in cases.items():
        row = archive[name]
        assert {k: int(row[k]) for k in asdict(b)} == asdict(b)
        d, t, h = (clusters[b.nd, b.nt, c] for c in ("d", "t", "h"))
        assert len(d) == 2 * b.nd and len(t) == len(h) == 4 * b.nt**2
        assert b.d_excited < len(d) and b.trimer_excited < len(t)
        q = np.array([2 * d[0] - t[0], 2 * d[0] - h[0]])
        np.testing.assert_allclose(releases(row)[:2], 1e6 * q, rtol=1e-12)
        waves = []
        for surface in coupled.load(SCATTERING / (name + ".npz")):
            assert isinstance(surface, shifted.Response) and surface.radius == 40.0
            np.testing.assert_allclose(surface.release, q, rtol=1e-12)
            j = surface.J
            # Unordered dd pairs include double excitation. The ground pair is open.
            pairs = math.comb(b.d_excited + 2, 2) - 1
            closed = pairs + (2 if j == 0 else 4) * b.trimer_excited
            rank = (3 + j) * (b.open_widths + 24) + (2 + j) * b.compact + closed * b.closed_widths
            diag = checks[name, j]
            assert int(row[f"j{j}_rank"]) == int(diag["dimension"]) == rank
            for field in ("refined_residual", "last_derivative_change", "moment_flux_change"):
                assert 0 <= float(diag[field]) <= 1e-7
            waves.extend((2 * j + 1) * fb.threshold(surface)[1])
        np.testing.assert_allclose(waves, [float(row[c + "_kev_b"]) for c in CHANNELS], rtol=1e-9)
        for i, branch in enumerate("pn"):
            assert float(row[f"s{branch}_kev_b"]) == pytest.approx(sum(waves[i::2]), rel=1e-9)


def test_independent_endpoint_solutions():
    rounding = rows(SCATTERING / "rounding.csv")
    assert [int(r["J"]) for r in rounding] == [0, 2]
    for r in rounding:
        assert float(r["refined_residual"]) < 1e-12
        assert float(r["max_partial_current_change"]) < 1e-7
    endpoints = rows(SCATTERING / "endpoints.csv")
    largest = {"primary", f"compact_control{continuum_study.COMPACT[-1]}"}
    expected = {(case, j, e) for case in largest for j in (0, 2) for e in (0, 100)}
    for r in endpoints:
        expected.remove((r["case"], int(r["J"]), float(r["energy_ev"])))
        assert 0 <= float(r["derivative_error"]) < 1e-7
    assert not expected
    checked = set()
    for r in rows(SCATTERING / "metric.csv"):
        assert 0 < float(r["norm_rcond"]) <= 1
        checked.add((r["case"], int(r["J"])))
    assert all((case, j) in checked for case in largest for j in (0, 2))


def check_thermal_sums_and_variations(base: Path):
    spectra = defaultdict(list)
    for r in rows(base / "levels.csv"):
        assert 0 < float(r["local_j0_ev"]) == float(r["local_j2_ev"]) <= 100
        levels = spectra[key(r)]
        assert int(r["level"]) == len(levels)
        levels.append((float(r["e_ev"]), *partial(r, "_s")))
    assert len(spectra) == 180 and all(len(v) == 40 for v in spectra.values())
    cases = inventory(base)
    release = releases(cases["primary"])
    direct = {}
    remaining = {(path, temp) for path in spectra for temp in (100.0, 300.0)}
    for r in rows(base / "thermal.csv"):
        temp = float(r["temperature_k"])
        remaining.remove((key(r), temp))
        data = np.asarray(spectra[key(r)])
        weights = np.exp(-(data[:, 0] - data[0, 0]) * eV / (k * temp))
        rates = (weights / weights.sum()) @ data[:, 1:]
        np.testing.assert_allclose(partial(r, "_s"), rates, rtol=1e-9, atol=0)
        check_log(r, "output_ev_s", rates @ release)
        check_log(r, "rate_s", rates.sum())
        for i, branch in enumerate("pn"):
            check_log(r, branch + "_s", rates[i::2].sum())
        if r["variant"] == "direct":
            direct[key(r, "temperature_k")] = rates
    assert not remaining and len(direct) == 90
    expected = {(name, setting) for name in cases for setting in direct}
    for r in rows(base / "thermal_variations.csv"):
        setting = key(r, "temperature_k")
        expected.remove((r["case"], setting))
        rates = partial(r, "_s")
        for i, branch in enumerate("pn"):
            check_log(r, branch + "_s", rates[i::2].sum())
        check_log(r, "rate_s", rates.sum())
        if r["case"] == "primary":
            np.testing.assert_allclose(rates, direct[setting], rtol=1e-9, atol=0)
    assert not expected


def check_window_budgets_driven_events_and_gains(base: Path):
    cases = inventory(base)
    release = releases(cases["primary"])
    budget = rows(ROOT / "coupled/window_bound.csv")
    reference = {(r["dataset"], key(r, "temperature_k", "phase_deg")): r for r in budget}
    assert len(reference) == len(budget) == 760
    direct = {}
    for dataset, count in (("driven", 720), ("refinement", 40)):
        drives = rows(base / (dataset + ".csv"))
        assert len(drives) == count
        for r in drives:
            cost = reference.pop((dataset, key(r, "temperature_k", "phase_deg")))
            for field in ("duration_fs", "positive_work_ev"):
                assert float(r[field]) == pytest.approx(float(cost[field]), rel=1e-9, abs=0)
            assert int(cost["segments"]) == 20 * int(r["steps"])
            assert release.max() <= float(cost["max_release_ev"])
            assert float(r["log10_gain"]) < float(cost["log10_window_bound"])
            events = partial(r)
            work = float(r["positive_work_ev"])
            energy = events * release
            for i, branch in enumerate("pn"):
                check_log(r, branch, events[i::2].sum())
            check_log(r, "events", events.sum())
            check_log(r, "output_ev", energy.sum())
            check_log(r, "gain", energy.sum() / work)
            check_log(r, "j0_gain", energy[:2].sum() / work)
            check_log(r, "j2_gain", energy[2:].sum() / work)
            if dataset == "driven" and r["variant"] == "direct":
                direct[key(r, "phase_deg")] = r
    assert not reference and len(direct) == 180
    expected = {(name, setting) for name in cases for setting in direct}
    for r in rows(base / "variations.csv"):
        setting = key(r, "phase_deg")
        expected.remove((r["case"], setting))
        drive = direct[setting]
        gain = sum(10 ** float(r[f"log10_j{j}_gain"]) for j in (0, 2))
        check_log(r, "gain", gain)
        mean_release = gain * float(drive["positive_work_ev"]) / 10 ** float(r["log10_events"])
        q = releases(cases[r["case"]])
        assert q.min() <= mean_release <= q.max()
        if r["case"] == "primary":
            for field in resolved_compare.LOGS:
                assert float(r[field]) == pytest.approx(float(drive[field]), abs=1e-9)
    assert not expected


def check_coherent_events_from_fresh_trajectory(base: Path):
    # Resolve one pulse from the electronic input without using any cached density.
    task = next(t for t in approach.datasets() if t[3].name == "TiD2")
    record = inner.load_path(ROOT / "inner", ROOT / "nonlinear", task)
    identity = inner._identity(record) | dict(variant="direct")
    drive = next(
        r
        for r in rows(base / "driven.csv")
        if all(r[k] == str(v) for k, v in identity.items()) and float(r["phase_deg"]) == 90
    )
    levels = [r for r in rows(base / "levels.csv") if key(r) == key(drive)]
    rate = np.array([partial(r, "_s") for r in levels])
    phase = np.array([[float(r[f"phase_{c}_rad"]) for c in CHANNELS] for r in levels])
    a = (np.sqrt(rate) * np.exp(1j * phase)).T
    with threadpool_limits(limits=1):
        spectrum, _, _ = nonlinear.spectrum(inner.Surface(record))
        density = np.empty((len(levels), len(levels)), complex)
        pulse = nuclear._drive(study.Plan(), int(drive["steps"]), 90.0)
        trace = dynamics.propagate(spectrum, pulse, integrated_density=density)
        counts = np.diag(a @ density @ a.conj().T).real
    assert trace.positive_work_ev == pytest.approx(float(drive["positive_work_ev"]), rel=1e-7)
    np.testing.assert_allclose(counts, partial(drive), rtol=1e-5, atol=0)


def check_stability_archive(base: Path):
    tables = resolved_compare.assess(base)
    for table in ("steps", "crystals", "stability"):
        archived = rows(base.parent / (table + ".csv"))
        for a, b in zip(archived, tables[table], strict=True):
            label = "case" if table == "steps" else "final"
            assert (a["model"], a["series"], a[label]) == ("expanded", b["series"], b[label])
            if b["passed"] is None:
                assert a["passed"] == "" and a["status"] == "insufficient"
            else:
                assert int(a["passed"]) == b["passed"]
            assert float(a["max_change_pct"]) == pytest.approx(b["max_change_pct"], abs=1e-9)


def test_thermal_sums_and_variations():
    check_thermal_sums_and_variations(DATA)


def test_window_budgets_driven_events_and_gains():
    check_window_budgets_driven_events_and_gains(DATA)


def test_coherent_events_from_fresh_trajectory():
    check_coherent_events_from_fresh_trajectory(DATA)


def test_stability_archive():
    check_stability_archive(DATA)
