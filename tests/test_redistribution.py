"""Grid, trajectory, conservation and response checks without a QE process."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from cf import qe
from cf import redistribution as rd


def _mock_step(folder, dr=0.0, *, grid=(12, 10, 10), leak=0.0):
    """Analytic periodic pair. On stretching, the first H wraps from x=0 to ~4."""
    folder.mkdir()
    alat = 4.0 / qe.BOHR_A
    x1, x2 = (-dr / 8) % 1, 0.5 + dr / 8
    nx, ny, nz = grid
    xml = f"""
    <espresso><exit_status>0</exit_status>
    <output><convergence_info><scf_conv><convergence_achieved>true</convergence_achieved>
    </scf_conv></convergence_info><atomic_structure>
    <atomic_positions><atom name="H">{x1 * alat} 0 0</atom>
    <atom name="H">{x2 * alat} 0 0</atom></atomic_positions>
    <cell><a1>{alat} 0 0</a1><a2>0 {alat} 0</a2><a3>0 0 {alat}</a3></cell>
    </atomic_structure><band_structure><nelec>2</nelec></band_structure>
    <basis_set><fft_grid nr1="{nx}" nr2="{ny}" nr3="{nz}"/></basis_set>
    </output></espresso>"""
    (folder / "cf.xml").write_text(xml)
    wave = np.cos(2 * np.pi * (np.indices(grid)[0] / nx - 0.25))
    total = 2 / 64 + 0.004 * dr * wave + leak
    deformation = 0.0001 + (0.003 * dr + 0.001 * dr**2) * wave
    for number, field in zip(rd.PLOTS, (total, deformation), strict=True):
        text = f"""
{nx} {ny} {nz} {nx} {ny} {nz} 2 1
0 {alat} 0 0 0 0 0
1 0 0
0 1 0
0 0 1
0 0 0 {number}
1 H 1
1 {x1} 0 0 1
2 {x2} 0 0 1
"""
        vector = (field * qe.BOHR_A**3).ravel(order="F")
        (folder / f"charge{number}.dat").write_text(text + " ".join(map(str, vector)))
    return folder


def _ball_factor(q, radius):
    z = q * radius
    return 4 * np.pi * (np.sin(z) - z * np.cos(z)) / q**3


def test_spherical_integral_oblique_cell():
    cell = np.array([[5, 0, 0], [0.3, 4, 0], [0.7, 0.1, 6]])
    frac = np.array([0.98, 0.61, 0.05])
    center = frac @ cell
    grid = (12, 15, 17)
    radius = 0.6
    weights = rd._sphere_weights(grid, cell, center, radius)
    np.testing.assert_allclose(
        rd._sphere_weights(grid, cell, center + cell[0], radius), weights, atol=1e-12
    )
    assert weights.sum() == pytest.approx(4 * np.pi * radius**3 / 3, abs=1e-12)
    m = np.array([2, -1, 1])
    q = 2 * np.pi * np.linalg.norm(m @ np.linalg.inv(cell).T)
    points = np.indices(grid).reshape(3, -1).T / np.array(grid)
    field = np.sin(2 * np.pi * (points @ m))
    integral = _ball_factor(q, radius) * np.sin(2 * np.pi * (frac @ m))
    assert np.sum(weights * field.reshape(grid)) == pytest.approx(integral, abs=1e-12)


def test_archive_wrapping_grid_change_and_even_response(tmp_path):
    displacements = [0.2, -0.6, 0.0, -0.2]
    folders = [
        _mock_step(tmp_path / str(i), dr, grid=(8 if i == 2 else 12, 10, 10))
        for i, dr in enumerate(displacements)
    ]
    out = tmp_path / "result"
    rows = rd.archive(folders, out, (0, 1), reference=2)
    report = json.loads((out / "charge.json").read_text())
    assert report["points"] == rows
    assert report["grid"] == [12, 10, 10]
    assert report["derivative_indices"] == [3, 0]
    np.testing.assert_allclose(report["center_a"], [1, 0, 0])
    amplitude = _ball_factor(np.pi / 2, rd.RADIUS_A)
    for dr, record in zip(displacements, rows, strict=True):
        assert record["distance_a"] == pytest.approx(2 + dr)
        assert record["integrated_e"] == pytest.approx(2, abs=1e-12)
        assert record["deformation_offset_e"] == pytest.approx(0.0001 * 64)
        assert record["sphere_change_e"] == pytest.approx(amplitude * 0.004 * dr, abs=1e-13)
        assert record["sphere_redistributed_e"] == pytest.approx(
            amplitude * (0.003 * dr + 0.001 * dr**2), abs=1e-13
        )
        assert record["sphere_nonlinear_e"] == pytest.approx(amplitude * 0.001 * dr**2, abs=1e-13)
        assert record["nonlinear_e"] == pytest.approx(abs(dr) * record["moved_e"] / 4, abs=1e-13)
    with np.load(out / "profiles.npz", allow_pickle=False) as profiles:
        assert profiles["density_e_a3"].shape == (4, 161)
        assert profiles["x_a"][80] == 0
        np.testing.assert_allclose(profiles["distance_a"], 2 + np.asarray(displacements))
        np.testing.assert_allclose(
            profiles["density_e_a3"][:, 80], 2 / 64 + 0.004 * np.asarray(displacements)
        )


def test_charge_loss_and_bad_geometry_rejected(tmp_path):
    folders = [
        _mock_step(tmp_path / str(i), dr, leak=0.01 * i) for i, dr in enumerate((0, -0.2, 0.2))
    ]
    with pytest.raises(ValueError, match="conservation"):
        rd.archive(folders, tmp_path, (0, 1))
    metadata = [rd._metadata(f) for f in folders]
    with pytest.raises(ValueError, match="distinct deuterons"):
        rd._geometry(metadata, (0, 0), (0, 0, 0), 0)
    metadata[2][1][0, 1] += 0.001
    with pytest.raises(ValueError, match="symmetric"):
        rd._geometry(metadata, (0, 1), (0, 0, 0), 0)


@pytest.mark.parametrize("radii", [[2, 1.9, 1.8], [2, 1.9, 2.2], [2, 1.8, 2.2, 1.8]])
def test_bad_stencils(radii):
    with pytest.raises(ValueError):
        rd._bracket(np.array(radii), 0)


def test_native_field_identity(tmp_path):
    folder = _mock_step(tmp_path / "test")
    meta = rd._metadata(folder)
    (folder / "charge9.dat").write_bytes((folder / "charge0.dat").read_bytes())
    with pytest.raises(ValueError, match="Unexpected pp.x field"):
        rd._read_field(folder, 9, *meta[:3])


def test_known_restart_density_and_atomic_form_factor(tmp_path, monkeypatch):
    h5py = pytest.importorskip("h5py")
    folder = _mock_step(tmp_path / "test")
    cell, positions, symbols, _ = rd._metadata(folder)
    restart = folder / "cf.save"
    restart.mkdir()
    # Unit radial shell at one bohr. The q-dependent factor is sin(q)/q.
    upf = b"""<UPF><PP_MESH><PP_R>0 1 11</PP_R><PP_RAB>1 1 1</PP_RAB></PP_MESH>
    <PP_RHOATOM>0 0.75 0</PP_RHOATOM></UPF>"""
    monkeypatch.setitem(qe.DIGESTS, "H", hashlib.sha256(upf).hexdigest())
    (restart / qe.upf("H")).write_bytes(upf)
    q = 2 * np.pi * qe.BOHR_A / 4
    with h5py.File(restart / "charge-density.hdf5", "w") as h5:
        h5.attrs.update(gamma_only=np.bytes_(".FALSE."), ngm_g=3, nspin=1)
        m = h5.create_dataset("MillerIndices", data=np.array([[0, 0, 0], [0, 1, 0], [0, -1, 0]]))
        for i, row in enumerate(q * np.eye(3), start=1):
            m.attrs[f"bg{i}"] = row
        h5["rhotot_g"] = np.array([2, 0, 0.2, 0, 0.2, 0]) * qe.BOHR_A**3 / 64
    dims = rd._grid(folder)
    n, d = rd._restart_fields(folder, cell, positions, symbols, dims)
    mode = np.cos(2 * np.pi * np.indices(dims)[1] / dims[1])
    np.testing.assert_allclose(n, (2 + 0.4 * mode) / 64, rtol=0, atol=1e-12)
    np.testing.assert_allclose(d, (0.4 - 4 * np.sin(q) / q) * mode / 64, rtol=0, atol=1e-10)


def test_pp_resume(tmp_path, monkeypatch):
    folder = _mock_step(tmp_path / "test")
    calls = []

    def process(args, *, stdout, **kwargs):
        calls.append(Path(args[-1]).stem)
        stdout.write("JOB DONE.\n")

    monkeypatch.setattr(rd.subprocess, "run", process)
    monkeypatch.setattr(rd.shutil, "which", lambda path: str(tmp_path / "pp.x"))
    for _ in range(2):
        rd.postprocess(folder)
    assert calls == ["charge0", "charge9"]
    with (folder / "cf.xml").open("a") as stream:
        stream.write("\n")
    rd.postprocess(folder)
    assert len(calls) == 4


def test_archived_grid_comparisons():
    checks = Path(__file__).resolve().parents[1] / "results/nonlinear/charge_check.json"
    rows = json.loads(checks.read_text())
    assert len({(r["path"], r["point"], r["offset"]) for r in rows}) == len(rows) == 18
    assert sum(np.prod(r["grid"]) for r in rows) == 5702715
    assert {r["path"] for r in rows if r["distance_a"] == 0.2} == {
        "PdD075_+0.0000_4-5",
        "TiD2_+0.0000_4-5",
    }
    for r in rows:
        for field in ("density", "deformation"):
            assert 0 <= r[f"{field}_rms_e_a3"] <= r[f"{field}_max_e_a3"] < 1e-8


def test_archived_titanium_profile():
    path = Path(__file__).resolve().parents[1] / "results/nonlinear/paths/TiD2_+0.0000_4-5"
    report = json.loads((path / "charge.json").read_text())
    rows = report["points"]
    ref = report["reference"]
    lo, hi = report["derivative_indices"]
    with np.load(path / "profiles.npz", allow_pickle=False) as fields:
        r = fields["distance_a"]
        np.testing.assert_allclose(r, [row["distance_a"] for row in rows])
        assert fields["density_e_a3"].shape == fields["deformation_e_a3"].shape == (len(r), 161)
        # This particular fluorite bond has reflection symmetry about its midpoint.
        for field in ("density_e_a3", "deformation_e_a3"):
            np.testing.assert_allclose(fields[field], fields[field][:, ::-1], rtol=0, atol=1e-6)
        k = int(np.argmin(abs(r - 1.10)))
        delta = np.array([row["sphere_redistributed_e"] for row in rows])
        linear = (delta[hi] - delta[lo]) / (r[hi] - r[lo]) * (r[k] - r[ref])
        assert rows[k]["sphere_change_e"] == pytest.approx(0.309, abs=5e-4)
        assert delta[k] == pytest.approx(0.099, abs=5e-4)
        assert linear == pytest.approx(0.029, abs=5e-4)
        assert delta[k] - linear == pytest.approx(rows[k]["sphere_nonlinear_e"], abs=1e-10)
