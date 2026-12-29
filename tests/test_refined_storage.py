"""Compare the two electronic storage modes using a small independent cell."""

import json
import math
from pathlib import Path
from xml.etree.ElementTree import fromstring
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1] / "results/refined"


def test_storage_control():
    with ZipFile(ROOT / "storage-control.zip") as archive:
        runs = {}
        for name, mesh, mode in (
            ("seed", 8, "nowf"),
            ("memory", 10, "nowf"),
            ("disk", 10, "medium"),
        ):
            xml = fromstring(archive.read(f"{name}/data-file-schema.xml"))
            log = archive.read(f"{name}/pw.log")
            assert log.count(b"JOB DONE.") == 1
            assert (b"The initial density is read from file" in log) == (name != "seed")
            assert xml.findtext("exit_status") == "0"
            assert xml.findtext("input/control_variables/disk_io") == mode
            out = xml.find("output")
            k = out.find("band_structure/starting_k_points/monkhorst_pack")
            assert all(int(k.get("nk" + i)) == mesh and k.get("k" + i) == "1" for i in "123")
            assert out.findtext("convergence_info/scf_conv/convergence_achieved") == "true"
            assert 0 <= float(out.findtext("convergence_info/scf_conv/scf_error")) < 5e-8
            e = float(out.findtext("total_energy/etot"))
            f = list(map(float, out.findtext("forces").split()))
            assert len(f) == 6 and all(math.isfinite(v) for v in [e, *f])
            runs[name] = (e, f)
        assert archive.read("memory/pw.in").replace(b"'nowf'", b"'medium'") == archive.read(
            "disk/pw.in"
        )
        assert json.loads(archive.read("metadata.json"))["output_wavefunctions"] == {
            "seed": 0,
            "memory": 0,
            "disk": 110,
        }
        e, forces = runs["memory"]
        f, other = runs["disk"]
        assert abs(e - f) < 1e-12
        assert max(abs(x - y) for x, y in zip(forces, other, strict=True)) < 1e-12
