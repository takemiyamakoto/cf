"""Test the outer mesh audit without launching an electronic calculation."""

import hashlib
import json
from pathlib import Path
from xml.etree.ElementTree import fromstring
from zipfile import ZipFile

import pytest

from cf import approach, nonlinear, qe
from cf import refined_pw as pw

SOURCE = Path(__file__).resolve().parents[1] / "results/nonlinear"


def test_symmetry_against_independent_mesh_controls():
    rows = list(pw.controls(SOURCE))
    assert len(rows) == 90
    eligible = [r for r in rows if r["eligible"]]
    assert len(eligible) == 62
    assert sum(not r["dense"] for r in rows) == 4
    assert sum(r["dense"] and not r["smooth"] for r in rows) == 24
    assert max(r["error_ev"] for r in eligible) < 1.3e-6
    assert max(r["slope_error_ev_a"] for r in eligible) < 3.4e-4
    assert max(r["force_error_ev_a"] for r in eligible) < 3.9e-4
    tasks = list(approach.paths())
    assert sum(len(list(pw.direct(t))) for t in tasks) == 406
    assert len({pw.input_text(t[1], t[3], r, 4) for t in tasks for _, r in pw.direct(t)}) == 397


@pytest.mark.parametrize("material", ["YD2", "ZrD15"])
def test_odd_dense_or_smooth_axis_requires_direct_extension(material):
    task = next(t for t in approach.paths() if t[1].name == material and not t[2])
    name, c, _, pair, _ = task
    assert len(list(pw.direct(task))) == len(approach.radii(c.atoms.get_distance(*pair)))
    folder = SOURCE / "paths" / name
    record = json.loads((folder / "surface.json").read_text())
    record["mesh"] = 2
    points = record["points"]
    with ZipFile(folder / "pw.zip") as zipped:
        for k in (1, 2):
            grid = fromstring(zipped.read(f"{k:02d}/cf.xml")).find("output/basis_set/fft_smooth")
            points[k]["fft_smooth"] = [int(grid.get(f"nr{i}")) for i in (1, 2, 3)]
            points[k - 3]["kind"] = "scf"
            with pytest.raises(ValueError, match="FFT grid"):
                pw._extend(c, pair, points, k, points[k - 3]["r_a"])
    checks = list(pw.independent_checks(task, record))
    assert len(checks) == 2 and not any(r["eligible"] for r in checks)
    with pytest.raises(ValueError, match="extension map"):
        pw._extend(c, pair, points, 1, points[-2]["r_a"] + 0.01)


@pytest.fixture
def raw_path(tmp_path, monkeypatch):
    """Use prior PdD XML with mock warm-start metadata only in pytest's temporary tree."""
    task = next(t for t in approach.paths() if t[1].name == "PdD" and not t[2])
    name, c, _, pair, _ = task
    path = tmp_path / "work/k4" / name
    pp = tmp_path / "pseudo"
    pp.mkdir()
    symbols = set(c.atoms.get_chemical_symbols())
    for s in symbols:
        (pp / qe.upf(s)).write_bytes(s.encode())
        monkeypatch.setitem(qe.DIGESTS, s, hashlib.sha256(s.encode()).hexdigest())
    with ZipFile(SOURCE / "fine" / name / "pw.zip") as archived:
        for k, r in pw.direct(task):
            folder = path / f"{k:02d}"
            (folder / "cf.save").mkdir(parents=True)
            (folder / "pseudo").symlink_to(pp, target_is_directory=True)
            (folder / "seed.json").write_text(json.dumps(dict(mesh=2, sha256="a" * 64)))
            (folder / "pw.in").write_text(pw.input_text(c, pair, r, 4))
            xml = archived.read(f"{k:02d}/cf.xml").replace(
                b"<disk_io>low</disk_io>", b"<disk_io>nowf</disk_io>"
            )
            (folder / "cf.save/data-file-schema.xml").write_bytes(xml)
            energy = float(fromstring(xml).findtext("output/total_energy/etot"))
            (folder / "pw.log").write_text(
                "".join(f"./pseudo/{qe.upf(s)}\n" for s in symbols)
                + "The initial density is read from file :\n ./cf.save/charge-density\n"
                + f"! total energy = {2 * energy:.8f} Ry\nJOB DONE.\n"
            )
    return task, path


def test_archive_verifies_xml_and_symmetry(raw_path, tmp_path):
    task, path = raw_path
    name, c, _, pair, _ = task
    work = tmp_path / "work"
    out = tmp_path / "archive"
    record = pw.surface(task, 4, work)
    assert pw.archive(task, 4, work, out) == pw.verify(task, 4, out) == record
    assert not list(pw.independent_checks(task, record))
    original = json.loads((SOURCE / "fine" / name / "surface.json").read_text())
    reference = nonlinear.Surface(original)
    refined = nonlinear.Surface(record)
    for point in record["points"]:
        assert refined(point["r_a"]) == pytest.approx(reference(point["r_a"]), abs=2e-6)
    for k in (1, 2):
        p = record["points"][k - 3]
        assert p["kind"] == "symmetry" and p["source_index"] == k
        assert "scf_steps" not in p
        assert p["gradient_ev_a"] == -record["points"][k]["gradient_ev_a"]
        assert p["symmetry"]["dense"] and p["symmetry"]["smooth"]
    assert pw.read_point(path / "00", c, pair, record["reference_a"], 4)["seed"]["mesh"] == 2
    saved = out / "k4" / name
    with ZipFile(saved / "pw.zip") as f:
        assert len(f.namelist()) == 4 * len(list(pw.direct(task))) + 1
        assert f.read("00/cf.xml") == (path / "00/cf.save/data-file-schema.xml").read_bytes()
        assert f.read("00/pw.in") == (path / "00/pw.in").read_bytes()
    record["points"][-1]["energy_ha"] += 0.01
    (saved / "surface.json").write_text(json.dumps(record))
    with pytest.raises(ValueError, match="surface differs"):
        pw.verify(task, 4, out)
    with ZipFile(saved / "pw.zip", "a") as f:
        f.writestr("99/cf.xml", b"")
    with pytest.raises(ValueError, match="archive entries"):
        pw.verify(task, 4, out)


def test_rejects_inconsistent_raw_data(raw_path):
    task, path = raw_path
    _, c, _, pair, _ = task
    folder = path / "00"
    r = c.atoms.get_distance(*pair)
    for filename, data, reason in (
        ("pw.in", b"bad", "input geometry"),
        ("pw.log", b"JOB DONE.", "warm start"),
        (
            "pw.log",
            (folder / "pw.log").read_bytes().replace(b"energy =", b"energy = 0"),
            "energies",
        ),
        ("seed.json", b'{"mesh": 4, "sha256": "a"}', "starting-density"),
        ("pseudo/" + qe.upf("H"), b"wrong", "pseudopotential"),
    ):
        file = folder / filename
        original = file.read_bytes()
        file.write_bytes(data)
        with pytest.raises(ValueError, match=reason):
            pw.read_point(folder, c, pair, r, 4)
        file.write_bytes(original)
    (folder / "cf.xml").write_bytes(b"stale")
    with pytest.raises(ValueError, match="conflicting XML"):
        pw.read_point(folder, c, pair, r, 4)
