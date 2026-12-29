"""All-electron, fixed-basis molecular checks, including the united limit."""

import json
import math
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import erf

from cf import qe
from cf import united_atom as ua

RESULTS = Path(__file__).resolve().parents[1] / "results"


def _archive():
    return json.loads((RESULTS / "inner/molecule/check.json").read_text())


def test_normalized_gaussian_coulomb_field():
    radius = np.geomspace(1e-8, 9, 90)
    for a in (0.04, 1, 30, 2.5e6):
        field = 4 * np.pi * (a / np.pi) ** 1.5 * ua._radial_potential(radius, 0, a, 0)
        np.testing.assert_allclose(field, erf(np.sqrt(a) * radius) / radius, rtol=1e-12)


@pytest.mark.parametrize(("n", "degree"), [(2, 2), (6, 2), (8, 4), (14, 12), (20, 20)])
def test_anisotropic_gaussian_multipoles(n, degree):
    a, r = 2.3, 1.17
    inner = quad(lambda x: x ** (n + 2 + degree) * math.exp(-a * x * x), 0, r)[0]
    outer = quad(lambda x: x ** (n + 1 - degree) * math.exp(-a * x * x), r, np.inf)[0]
    field = inner / r ** (degree + 1) + r**degree * outer
    assert ua._radial_potential(r, n, a, degree) == pytest.approx(field, rel=1e-10)


def test_midpoint_archive():
    data = _archive()
    assert data["electrons"] == 2 and data["xc"] == "PBE"
    assert data["hartree_ev"] == pytest.approx(qe.HA_EV)
    for basis, key, points in (
        (ua.BASIC, "basic", "basic_samples"),
        (ua.EXTENDED, "settings", "samples"),
    ):
        settings = data[key]
        assert all(settings[k] == v for k, v in asdict(basis).items())
        assert settings["grid_error"] < 1e-9 and settings["min_overlap"] > 1e-7
        rows = data[points]
        assert tuple(x["r_a"] for x in rows) == ua.RADII_A
        for x in rows:
            assert -3 < x["electronic_ha"] < -2
            assert x["step_ha"] < 1e-12 and x["orbital_change"] < 1e-8
            assert abs(x["integrated_e"] - 2) < 1e-9
            assert 0 < x["midpoint_e_bohr3"] < 5
        assert all(x["d_electronic_ev_a"] > 0 for x in rows[1:])
        # In atomic units E''(0) = (2π/3) n(0) for the spherical united density.
        curvature = 2 * np.pi * rows[0]["midpoint_e_bohr3"] / 3 * qe.HA_EV / data["bohr_a"] ** 2
        assert rows[0]["d_electronic_ev_a"] == 0
        assert rows[1]["d_electronic_ev_a"] / rows[1]["r_a"] == pytest.approx(curvature, rel=1e-7)
        assert abs(rows[0]["electronic_ha"] - rows[1]["electronic_ha"]) < 1e-12
        # The change at 1e-5 Å is resolvable in double precision.
        delta = qe.HA_EV * (rows[2]["electronic_ha"] - rows[0]["electronic_ha"])
        assert 2 * delta / rows[2]["r_a"] ** 2 == pytest.approx(curvature, rel=1e-5)


def test_independent_checks():
    data = _archive()
    assert abs(data["helium"]["electronic_ha"] - data["samples"][0]["electronic_ha"]) < 1e-8
    assert (
        abs(data["control_sample"]["electronic_ha"] - data["full_control"]["electronic_ha"]) < 1e-8
    )
    previous = json.loads((RESULTS / "nonlinear/molecule/check.json").read_text())
    ref = {
        p["r_a"]: p["all_electron"]["energy_ha"] - data["bohr_a"] / p["r_a"]
        for p in previous["samples"]
    }
    for fine, basic in zip(data["samples"], data["basic_samples"], strict=True):
        r = fine["r_a"]
        error = qe.HA_EV * abs(fine["electronic_ha"] - basic["electronic_ha"])
        assert error < (0.0012 if r <= 0.2 else 0.014)
        if r in ref:
            assert abs(fine["electronic_ha"] - ref[r]) * qe.HA_EV < (0.0021 if r <= 0.2 else 0.016)
    assert set(ua.RADII_A).intersection(ref) == {0.1, 0.15, 0.2, 0.4, 0.6}


def test_reject_unsupported_geometry():
    for radii in ([], [-0.1], [np.inf], [np.nan], [0.0, 0.7]):
        with pytest.raises(ValueError):
            ua.solve(radii)


def test_live_force_and_hamiltonian():
    pytest.importorskip("pyscf")
    from threadpoolctl import threadpool_limits

    with threadpool_limits(limits=1):
        mol = ua.CONTROL.molecule()
        core = ua._core(mol, 0.0, np.s_[:, :])
        np.testing.assert_allclose(
            core, mol.intor("int1e_kin") + mol.intor("int1e_nuc"), atol=1.0e-10
        )
        solve, _ = ua._solver(ua.CONTROL)
        r, step = 0.20, 2e-5
        slope = (
            qe.HA_EV
            * (solve(r + step)["electronic_ha"] - solve(r - step)["electronic_ha"])
            / (2 * step)
        )
        center = solve(r)
        assert slope == pytest.approx(center["d_electronic_ev_a"], abs=1e-5)
        assert center["electronic_ha"] == pytest.approx(
            _archive()["control_sample"]["electronic_ha"], abs=1e-9
        )
