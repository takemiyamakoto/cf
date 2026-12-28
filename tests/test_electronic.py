"""Band response, archived spatial DOS, and QE conversion checks, all offline."""

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import alpha, c, eV, hbar

from cf import qe, screening
from cf.crystals import catalog


def test_weighted_fermi_response():
    # The occupations at mu=7 are exactly 3/4 and 1/4. The unequal weights
    # already include both spins. Each state's derivative is 3/(16 sigma).
    sigma, volume = 0.2, 10.0
    spread = sigma * math.log(3)
    result = screening.fermi_response([[7 - spread], [7 + spread]], [0.5, 1.5], 0.75, sigma, volume)
    assert result["mu_ev"] == pytest.approx(7, abs=1e-12)
    assert result["number_error"] < 1e-12
    assert result["dos_fd_relerr"] < 1e-7
    assert result["top_band_population"] == pytest.approx(0.75)
    assert result["dos_ev"] == pytest.approx(3 / (8 * sigma))
    density = 3 / (8 * sigma * volume)
    assert result["dos_ev_a3"] == pytest.approx(density)
    coulomb = alpha * hbar * c / eV * 1e10
    assert result["bulk_a"] == pytest.approx((4 * math.pi * coulomb * density) ** -0.5)
    assert result["kf_inv_a"] ** 3 == pytest.approx(3 * math.pi**2 * 0.75 / volume)


@pytest.mark.parametrize(
    "bad",
    [
        {"bands_ev": [[math.nan]]},
        {"bands_ev": [1.0]},
        {"weights_with_spin": [1.0]},
        {"weights_with_spin": [1.0, 1.0]},
        {"electrons": 2.0},
        {"sigma_ev": 0},
        {"volume_a3": -1},
    ],
)
def test_fermi_response_rejects_invalid_input(bad):
    args = dict(bands_ev=[[0.0]], weights_with_spin=[2.0], electrons=1, sigma_ev=0.2, volume_a3=8)
    with pytest.raises(ValueError):
        screening.fermi_response(**{**args, **bad})


def test_band_report_neutral_half_filled_level():
    data = dict(
        bands_ev=[[0.7]],
        weights_with_spin=[2.0],
        electrons=1.0,
        sigma_ev=0.2,
        cell_a=[[2, 0, 0], [0, 3, 0], [1, 1, 4]],
        material="test",
        strain=0,
        mesh=[1, 1, 1],
        fermi_ev=0.7,
    )
    report = screening.band_report(data)
    assert report["volume_a3"] == pytest.approx(24)
    # With a half-filled flat level, the derivative scales as 1/sigma.
    for field, sigma in [("frozen_010_a", 0.1), ("frozen_030_a", 0.3)]:
        assert report[field] / report["bulk_a"] == pytest.approx(math.sqrt(sigma / 0.2))
    with pytest.raises(ValueError):
        screening.band_report({**data, "fermi_ev": 0.8})


def test_clip_and_renormalize_preserve_integrated_dos():
    raw = np.array([[[-0.02, 0.02], [1.0, 3.0]]])
    target = 1.0001
    field, error, fraction = screening.normalize_ldos(raw, target)
    assert error == pytest.approx(1 - 1 / target)
    assert fraction == pytest.approx(0.02 / 4)
    np.testing.assert_allclose(field, np.maximum(raw, 0) * target * 4 / 4.02)
    assert field.mean() == pytest.approx(target)
    assert raw.min() == -0.02
    for grid, value in [(raw, 2.0), (raw[0], 1.0), (raw, 0.0), (raw * math.nan, 1.0)]:
        with pytest.raises(ValueError):
            screening.normalize_ldos(grid, value)


def test_pdd_archive_band_and_field_consistency():
    folder = Path(__file__).resolve().parents[1] / "results/screened/electronic/PdD_+0.0000"
    data = json.loads((folder / "bands.json").read_text(encoding="utf-8"))
    assert data["pseudopotentials"] == {qe.upf(s): qe.DIGESTS[s] for s in ("Pd", "H")}
    report = screening.band_report(data)
    assert report["volume_a3"] == pytest.approx(4.084**3 / 4, rel=1e-7)
    assert report["electrons"] == 19
    assert report["mu_deviation_ev"] < 1e-7
    assert report["dos_ev"] == pytest.approx(0.73667551, rel=1e-6)
    assert report["bulk_a"] == pytest.approx(0.35742066, rel=1e-6)
    with np.load(folder / "field.npz", allow_pickle=False) as arrays:
        field, error, fraction = screening.normalize_ldos(arrays["ldos_ev_a3"], report["dos_ev_a3"])
    assert error < 1e-5
    assert 0 < fraction < 0.02
    assert field.min() == 0
    assert field.mean() * report["volume_a3"] == pytest.approx(report["dos_ev"])


def test_primitive_geometry_and_mass():
    # Compare density and species without assuming a specific primitive basis.
    crystal = catalog()["PdD"].strained(-0.02)
    atoms = qe.primitive(crystal)
    assert sorted(atoms.get_chemical_symbols()) == ["H", "Pd"]
    assert atoms.get_volume() == pytest.approx((4.084 * 0.98) ** 3 / 4)
    data = dict(
        symbols=atoms.get_chemical_symbols(),
        cell_a=atoms.cell.array,
        positions_a=atoms.positions,
        electrons=19,
    )
    qe.check_geometry(data, crystal)
    for defect in [
        {"electrons": 18},
        {"positions_a": atoms.positions + 0.01},
        {"cell_a": atoms.cell.array * 1.01},
        {"symbols": ["H", "H"]},
    ]:
        with pytest.raises(ValueError):
            qe.check_geometry({**data, **defect}, crystal)
    text = qe.input_text(atoms, mesh=3, sigma_ev=0.18)
    assert "H 2.01410177812 " + qe.upf("H") in text
    assert "3 3 3 0 0 0" in text
    degauss = float(text.split("degauss=")[1].split()[0])
    assert degauss * qe.RY_EV == pytest.approx(0.18)


def test_pseudopotential_digest_guard(tmp_path, monkeypatch):
    content = b"fixture only"
    monkeypatch.setattr(qe, "DIGESTS", {"H": hashlib.sha256(content).hexdigest()})
    path = tmp_path / qe.upf("H")
    path.write_bytes(content)
    qe.potentials(tmp_path)
    path.write_bytes(content + b"x")
    with pytest.raises(ValueError, match="pseudopotential"):
        qe.potentials(tmp_path)


XML = """<espresso>
<general_info><creator VERSION="7.6"/></general_info>
<exit_status>0</exit_status>
<output>
 <convergence_info><scf_conv>
  <convergence_achieved>true</convergence_achieved>
  <n_scf_steps>5</n_scf_steps><scf_error>1e-9</scf_error>
 </scf_conv></convergence_info>
 <dft><functional>PBE</functional></dft>
 <atomic_structure alat="6">
  <cell><a1>6 0 0</a1><a2>0 6 0</a2><a3>0 0 6</a3></cell>
  <atomic_positions><atom name="H">1 2 3</atom></atomic_positions>
 </atomic_structure>
 <basis_set><ecutwfc>28</ecutwfc><ecutrho>290</ecutrho></basis_set>
 <total_energy><etot>-0.6</etot></total_energy>
 <band_structure>
  <lsda>false</lsda><noncolin>false</noncolin><smearing degauss="0.01">fd</smearing>
  <nks>1</nks><nbnd>1</nbnd><nelec>1</nelec><fermi_energy>-0.2</fermi_energy>
  <starting_k_points><monkhorst_pack nk1="1" nk2="1" nk3="1" k1="0" k2="0" k3="0"/></starting_k_points>
  <ks_energies><k_point weight="2">0 0 0</k_point><eigenvalues>-0.2</eigenvalues></ks_energies>
 </band_structure>
</output></espresso>"""


def test_xml_atomic_units_and_guards(tmp_path):
    path = tmp_path / "cf.xml"
    path.write_text(XML)
    data = qe.parse_xml(path)
    assert data["weights_with_spin"] == [2]
    assert data["mesh"] == [1, 1, 1]
    assert data["symbols"] == ["H"]
    np.testing.assert_allclose(data["positions_a"], np.array([[1, 2, 3]]) * qe.BOHR_A)
    np.testing.assert_allclose(data["cell_a"], 6 * np.eye(3) * qe.BOHR_A)
    assert data["sigma_ev"] == pytest.approx(0.01 * qe.HA_EV)
    assert data["fermi_ev"] == data["bands_ev"][0][0] == pytest.approx(-0.2 * qe.HA_EV)
    assert (data["cutoff_ry"], data["density_ry"]) == (56, 580)
    for old, new in (
        ("true", "false"),
        ("<exit_status>0", "<exit_status>1"),
        ("PBE", "LDA"),
        ("<lsda>false", "<lsda>true"),
        (' k1="0"', ' k1="1"'),
        ("<nbnd>1", "<nbnd>2"),
    ):
        path.write_text(XML.replace(old, new))
        with pytest.raises(ValueError):
            qe.parse_xml(path)


def test_cube_axes_order_and_conversion(tmp_path):
    path = tmp_path / "ldos.cube"
    path.write_text("""LDOS
scalar cube
1 0 0 0
2 1 0 0
1 0 3 0
3 0 0 2
1 1 0 0 0
0 1 2
3 4 5
""")
    cell = np.diag([2, 3, 6]) * qe.BOHR_A
    grid = qe.cube(path, cell)
    np.testing.assert_allclose(grid * qe.RY_EV * qe.BOHR_A**3, np.arange(6).reshape(2, 1, 3))
    with pytest.raises(ValueError, match="axes"):
        qe.cube(path, cell * 2)
