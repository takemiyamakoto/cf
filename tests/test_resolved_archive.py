"""Independent count, work and convergence checks on both crystal studies."""

import csv
import math
from pathlib import Path

import pytest

from cf import resolved_compare

ROOT = Path(__file__).resolve().parents[1] / "results/resolved"


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def key(r):
    return tuple(r[k] for k in ("material", "strain", "bond", "mesh", "variant", "phase_deg"))


@pytest.mark.parametrize("name", ["spinors", "nested"])
def test_all_drives_and_controls(name):
    folder = ROOT / name
    cases = {r["case"]: r for r in rows(folder / "scattering/convergence.csv")}
    rates = rows(folder / "thermal_variations.csv")
    assert len(rates) == 90 * len(cases)
    assert {r["case"] for r in rates} == cases.keys()
    for r in rates:
        combined = 10 ** float(r["log10_p_s"]) + 10 ** float(r["log10_n_s"])
        assert math.log10(combined) == pytest.approx(float(r["log10_rate_s"]), abs=1e-10)
    for dataset in ("driven", "refinement"):
        reference = {key(r): r for r in rows(ROOT.parent / "coupled" / (dataset + ".csv"))}
        current = rows(folder / (dataset + ".csv"))
        assert len(current) == len(reference) == (720 if dataset == "driven" else 40)
        for r in current:
            work = float(r["positive_work_ev"])
            ref = reference[key(r)]
            assert work == pytest.approx(float(ref["positive_work_ev"]), rel=1e-8, abs=0.0)
            assert float(r["duration_fs"]) == pytest.approx(float(ref["duration_fs"]), rel=1e-9)
            branches = [
                sum(10 ** float(r[f"log10_{c}_{b}"]) for c in ("j0", "d1", "d3")) for b in "pn"
            ]
            assert math.log10(sum(branches)) == pytest.approx(float(r["log10_events"]), abs=1e-10)
            energy = 1.0e6 * sum(
                n * float(cases["primary"][f"q{b}_mev"])
                for n, b in zip(branches, "pn", strict=True)
            )
            assert math.log10(energy / work) == pytest.approx(float(r["log10_gain"]), abs=1.0e-10)
    tables = resolved_compare.assess(folder)
    for table in ("steps", "crystals", "stability"):
        archived = [row for row in rows(ROOT / (table + ".csv")) if row["model"] == name]
        assert len(archived) == len(tables[table])
        for a, b in zip(archived, tables[table], strict=True):
            assert a["case" if table == "steps" else "final"] == b.get("case", b.get("final"))
            assert int(a["passed"]) == b["passed"]
            assert float(a["max_change_pct"]) == pytest.approx(b["max_change_pct"], abs=1.0e-9)
