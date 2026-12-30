"""Audit matched electronic controls without running a solver or loading any BLAS."""

import csv
import json
import math
from pathlib import Path
from xml.etree.ElementTree import fromstring
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1] / "results/refined"
BACKEND = ROOT / "backend-control.zip"
FLAGS = ("invalid", "divide_by_zero", "overflow", "underflow")


def test_exact_and_trapping_controls():
    with ZipFile(BACKEND) as z:
        for library in ("accelerate", "openblas"):
            rows = list(csv.DictReader(z.read(library + ".csv").decode().splitlines()))
            assert {(r["operation"], int(r["n"])) for r in rows} == {
                (op, n) for op in ("dgemm", "zgemm") for n in (1, 16, 64)
            }
            assert len(rows) == 6
            for r in rows:
                assert r["wrong_entries"] == "0"
                expected = int(library == "accelerate" and int(r["n"]) >= 16)
                assert all(int(r[k]) == expected for k in FLAGS)
        for bit in (1, 2):
            assert b"cblas_ztrsm" in z.read(f"trace/diagnose{bit}.txt")
            assert b"ztrsv_CUN" in z.read(f"trace/openblas{bit}.txt")
        assert b"DLAGTS" in z.read("trace/diagnose8.txt")
        last = z.read("trace/strict15.txt")
        assert b"FPCR f00" in last and b"JOB DONE." in last and b"TRAP" not in last


def values(xml):
    root = fromstring(xml)
    assert root.findtext("exit_status") == "0"
    out = root.find("output")
    assert out.findtext("convergence_info/scf_conv/convergence_achieved") == "true"
    err = float(out.findtext("convergence_info/scf_conv/scf_error"))
    energy = float(out.findtext("total_energy/etot"))
    forces = list(map(float, out.findtext("forces").split()))
    assert len(forces) == 3 * int(out.find("atomic_structure").get("nat"))
    assert 0 <= err < 5e-8 and all(math.isfinite(x) for x in [energy, *forces])
    bands = out.find("band_structure")
    assert math.isfinite(float(bands.findtext("fermi_energy")))
    k = bands.findall("ks_energies")
    assert len(k) == int(bands.findtext("nks")) > 0
    for point in k:
        for tag in ["eigenvalues", "occupations"]:
            data = point.findtext(tag).split()
            assert len(data) == int(bands.findtext("nbnd")) > 0
            assert all(math.isfinite(float(x)) for x in data)
    return energy, forces, err


def test_warm_controls():
    palladium = ROOT / "outer/k6/PdD_+0.0200_4-5/pw.zip"
    with (
        ZipFile(BACKEND) as z,
        ZipFile(ROOT / "storage-control.zip") as h,
        ZipFile(palladium) as pd,
    ):
        meta = json.loads(z.read("metadata.json"))
        for name in ("tiny", "memory", "disk", "PdD"):
            log = z.read(name + "/pw.log")
            assert log.count(b"JOB DONE.") == 1
            assert b"CF BLAS threads=1 OpenBLAS" in log
            assert b"CF FP invalid=0 divide_by_zero=0 overflow=0 underflow=0" in log
            assert b"floating-point exceptions" not in log and b"IEEE_" not in log
            e, f, err = values(z.read(name + "/cf.xml"))
            if name == "tiny":
                continue
            assert b"The initial density is read from file" in log
            if name == "PdD":
                ref, key = pd, "00"
                expected = json.loads(pd.read("00/seed.json"))["sha256"]
                data = pd.read("00/cf.xml")
            else:
                ref, key = h, name
                expected = json.loads(h.read("metadata.json"))["seed_charge_sha256"]
                data = h.read(name + "/data-file-schema.xml")
            assert meta[name]["seed_charge_sha256"] == expected
            assert z.read(name + "/pw.in") == ref.read(key + "/pw.in")
            assert b"IEEE_INVALID_FLAG" in ref.read(key + "/pw.log")
            before, force, residual = values(data)
            assert [residual, err] == meta[name]["scf_errors"]
            assert abs(e - before) == meta[name]["delta_ha"] < 5e-8
            delta = max(abs(a - b) for a, b in zip(f, force, strict=True))
            assert delta == meta[name]["delta_f_ha_bohr"] < 1e-6


def test_first_production_path_across_backend_change():
    with ZipFile(ROOT / "outer/k6/ZrD15_+0.0200_4-6/pw.zip") as z:
        for i in range(12):
            log = z.read(f"{i:02d}/pw.log")
            assert log.count(b"JOB DONE.") == 1
            assert b"The initial density is read from file" in log
            values(z.read(f"{i:02d}/cf.xml"))
            if i < 4:
                assert b"IEEE_INVALID_FLAG" in log
            else:
                assert b"CF BLAS threads=1 OpenBLAS" in log
                assert b"CF FP invalid=0 divide_by_zero=0 overflow=0 underflow=0" in log
                assert b"IEEE_" not in log and b"floating-point exceptions" not in log


def test_intermittent_underflow_leaves_the_electronic_result_unchanged():
    """Repeats of one point from the same density. Only two recorded underflow."""
    clear = b"CF FP invalid=0 divide_by_zero=0 overflow=0 underflow="
    path = ROOT / "outer/k6/ZrD2_+0.0200_4-5/pw.zip"
    with ZipFile(ROOT / "underflow-control.zip") as z, ZipFile(path) as production:
        meta = json.loads(z.read("metadata.json"))
        seed = json.loads(production.read("00/seed.json"))
        assert seed == {"mesh": 4, "sha256": meta["seed_charge_sha256"]}
        assert production.read("00/pw.log").count(clear + b"0") == 1
        energy, force, _ = values(production.read("00/cf.xml"))
        assert b"IEEE_INVALID_FLAG" in z.read("original/pw.log")
        for name in ("original", "stopped", "repeat"):
            log = z.read(name + "/pw.log")
            assert log.count(clear + b"1") == (name != "original")
            assert log.count(b"JOB DONE.") == (name != "stopped")
            assert z.read(name + "/pw.in") == production.read("00/pw.in")
            e, f, _ = values(z.read(name + "/cf.xml"))
            assert abs(e - energy) < 1e-11
            assert max(abs(a - b) for a, b in zip(f, force, strict=True)) < 1e-13
