import base64
import csv
import json
import math
import re
import shutil
import subprocess
import zlib
from importlib.resources import files
from pathlib import Path

import numpy as np
import pytest

from cf import dynamics, inner, nonlinear, pair, refined_nuclear, refined_replay, viewer
from cf.viewer import lattice

ROOT = Path(__file__).parents[1]
REFINED = ROOT / "results/refined"
PAGE = ROOT / "docs/viewer.html"


@pytest.fixture(scope="module")
def page():
    text = PAGE.read_text("utf-8")
    match = re.search(r'<script type="application/json" id="data">(.*?)</script>', text, re.S)
    return text, json.loads(match[1])


@pytest.fixture(scope="module")
def archive():
    with (REFINED / "driven.csv").open(encoding="utf-8", newline="") as f:
        return {
            (r["path"], float(r["phase_deg"])): r
            for r in csv.DictReader(f)
            if r["case"] == refined_nuclear.LARGEST.name
            and r["mesh"] == "6"
            and r["quadrature"] == "finest"
        }


@pytest.fixture(scope="module")
def solids():
    return {
        name: (c, forces, rho) for name, c, forces, rho in lattice.load(ROOT / "results/lattice")
    }


def _values(packed, dtype):
    return packed["scale"] * np.frombuffer(base64.b64decode(packed["data"]), dtype)


def test_replayed_density_matches_propagation():
    spectrum = pair.solve(2.2, 100.0, 0.4, levels=12, dx_a=0.004)
    drive = dynamics.Drive(phase_deg=90.0, steps_per_cycle=40)
    trace = dynamics.propagate(spectrum, drive)
    states = list(viewer.density_history(spectrum, drive, trace))
    assert [i for i, _ in states] == list(range(len(trace.times_fs)))
    np.testing.assert_allclose(states[-1][1], trace.rho, atol=1e-12)
    trace.mean_a[7] += 1e-6
    with pytest.raises(ArithmeticError, match="driven trajectory"):
        list(viewer.density_history(spectrum, drive, trace))


def test_quantiles_recover_a_gaussian():
    x = np.linspace(0, 4, 4001)
    psi = np.exp(-((x - 2) ** 2) / (4 * 0.1**2))[None]
    spectrum = pair.Spectrum.__new__(pair.Spectrum)
    object.__setattr__(spectrum, "x_a", x)
    object.__setattr__(spectrum, "psi", psi)
    q = viewer.quantiles(spectrum, np.ones((1, 1), complex))
    np.testing.assert_allclose(q, 2 + 0.1 * viewer.SCORES, atol=1e-3)


def test_packing_keeps_sign_and_scale():
    values = np.array([[0.03, -0.05], [0.0, 0.01]])
    back = _values(viewer._pack(values, np.int16), "<i2")
    np.testing.assert_allclose(back, values.ravel(), atol=1e-6)
    assert not _values(viewer._pack(np.zeros(3), np.int8), "i1").any()


def test_published_page_uses_current_template(page):
    text, data = page
    template = files("cf.viewer").joinpath("page.html").read_text("utf-8")
    before, after = template.split(viewer.MARK)
    assert text.startswith(before) and text.endswith(after)
    assert not re.search(r"""(?:src|href)=["']?(?:https?:)?//""", text)
    assert viewer.render(data) == text


def test_published_numbers_match_archive(page, archive):
    _, data = page
    seen = set()
    for path in data["paths"]:
        count = path["frames"], len(data["scores"])
        shift = _values(path["shift"], "i1").reshape(4, *count)
        assert path["shift"]["scale"] < 0.001 and not shift[:, 0].any()
        for run, moved in zip(path["runs"], shift, strict=True):
            row = archive[path["name"], run["phase"]]
            seen.add((path["name"], run["phase"]))
            assert run["work_ev"] == float(row["positive_work_ev"])
            for field in ("duration_fs", "log10_rate_s", "log10_gain"):
                assert run[field] == float(row[field])
            # Separation must increase with probability at every recorded time.
            assert (np.diff(np.array(path["rest_a"]) + moved, axis=1) > 0).all()
            assert 0 < run["closest_a"] <= path["rest_a"][0] < path["mean_a"]
    assert seen == archive.keys() and len(seen) == 156
    assert data["meshes"] == [6]


def test_published_trajectory_can_be_recalculated(page, archive):
    surfaces = refined_replay.surfaces(REFINED)
    name, record = next((n, r) for n, m, g, r in surfaces if m == 6 and g == "finest")
    rows = {phase: row for (path, phase), row in archive.items() if path == name}
    fresh = viewer.path_record((name, record, rows))
    saved = next(p for p in page[1]["paths"] if p["name"] == name)
    np.testing.assert_allclose(fresh["rest_a"], saved["rest_a"], atol=2e-6)
    for key, dtype in (("shift", "i1"), ("mean", "<i2"), ("force", "<i2")):
        a, b = (_values(p[key], dtype) for p in (fresh, saved))
        np.testing.assert_allclose(a, b, atol=1.01 * saved[key]["scale"])
    # The stored cloud and the independently recorded mean move together.
    spectrum, _, _ = nonlinear.spectrum(inner.Surface(record))
    assert abs(fresh["mean_a"] - np.interp(0, viewer.SCORES, fresh["rest_a"])) < 0.02
    assert spectrum.energies_ev[1] - spectrum.energies_ev[0] == pytest.approx(
        fresh["gap_mev"] / 1000
    )


def test_disagreement_with_archive_stops_the_build(archive):
    surfaces = refined_replay.surfaces(REFINED)
    name, record = next((n, r) for n, m, g, r in surfaces if m == 6 and g == "finest")
    rows = {p: dict(row) for (path, p), row in archive.items() if path == name}
    rows[0.0]["positive_work_ev"] = str(1.001 * float(rows[0.0]["positive_work_ev"]))
    with pytest.raises(ArithmeticError, match="positive_work_ev"):
        viewer.path_record((name, record, rows))


def test_explained_energy_balance_matches_the_archive(page, archive):
    """The page quotes the work, the energy of one fusion and the fusions per pair."""
    data = page[1]
    assert data["fusion_ev"] == dynamics.FUSION_EV
    for path in data["paths"]:
        for run in path["runs"]:
            events = run["log10_events"]
            assert events == float(archive[path["name"], run["phase"]]["log10_events"])
            # The page says that this is fewer than one fusion per atom in the universe.
            assert events < -80
            # The two branches are almost equally likely, so the average energy fits within 2%.
            gain = events + math.log10(data["fusion_ev"] / run["work_ev"])
            assert run["log10_gain"] == pytest.approx(gain, abs=0.009)


def test_published_lattice_can_be_recalculated(page, solids):
    published = {c["name"]: c for c in page[1]["lattice"]["crystals"]}
    assert published.keys() == solids.keys() and len(solids) == 30
    blur = {p["name"]: p["blur_a"] for p in page[1]["paths"]}
    for name in ("PdD_+0.0200", "TiD2_v2_2_-0.0200"):
        fresh, pairs = viewer.lattice_record((name, *solids[name]))
        saved = published[name]
        np.testing.assert_allclose(fresh["energy_mev"], saved["energy_mev"], atol=0.002)
        assert fresh["density"] == saved["density"]
        assert fresh["spread_d_a"] == pytest.approx(saved["spread_d_a"], abs=2e-5)
        for pair_name, value in pairs.items():
            np.testing.assert_allclose(value, blur[pair_name], atol=2e-5)


MEASURE = """
const D=JSON.parse(require('fs').readFileSync(0,'utf8')), S={vibration:true}, HBAR=.6582119569;
const dot=(a,b)=>a.reduce((t,x,d)=>t+x*b[d],0), bytes=b=>new Uint8Array(Buffer.from(b,'base64'));
let struct,solid,scene,seed=1;
const random=()=>(seed=seed*48271%2147483647)/2147483647*2*Math.PI;
PAGE
const out={};
for(solid of D.lattice.crystals){
  struct=D.structures.find(s=>s.name===solid.name.replace(/_[^_]*$/,''));
  scene={atoms:struct.symbols.map((s,i)=>({i,s,n:[i%3,1,-i%2],p:[0,0,0],x:[0,0,0]}))};
  vibrate();const sum={};
  for(let t=0;t<1500;t++){for(let k=0;k<motion.phase.length;k++)motion.phase[k]=random();shake(t);
    for(const a of scene.atoms){const k=sum[a.s==='D'?'D':'metal']??=[0,0];for(const x of a.x){k[0]+=x*x;k[1]++}}}
  out[solid.name]=Object.fromEntries(Object.entries(sum).map(([k,v])=>[k,Math.sqrt(v[0]/v[1])]))}
console.log(JSON.stringify(out))
"""


@pytest.mark.skipif(shutil.which("node") is None, reason="needs Node.js")
def test_drawn_motion_has_the_calculated_spread(page):
    """Run the page's own functions and average the movement over its random phases."""
    text, data = page
    functions = text[text.index("let motion=null;") : text.index("/* Carry the electron shells")]
    kept = json.dumps({key: data[key] for key in ("lattice", "structures")})
    done = subprocess.run(
        ["node", "-e", MEASURE.replace("PAGE", functions)],
        input=kept,
        capture_output=True,
        text=True,
        check=True,
    )
    drawn = json.loads(done.stdout)
    assert len(drawn) == len(data["lattice"]["crystals"])
    for saved in data["lattice"]["crystals"]:
        # Four wave vectors hold slightly less variance than the dense mesh.
        assert 0.93 < drawn[saved["name"]]["D"] / saved["spread_d_a"] < 1.02
        assert 0.93 < drawn[saved["name"]]["metal"] / saved["spread_metal_a"] < 1.02


def test_published_density_holds_the_valence_electrons(page, solids):
    low, high = np.log(page[1]["lattice"]["density_range"])
    for saved in page[1]["lattice"]["crystals"]:
        c = solids[saved["name"]][0]
        level = np.frombuffer(zlib.decompress(base64.b64decode(saved["density"])), np.uint8) / 255
        electrons = np.exp(low + level * (high - low)).mean() * c.atoms.get_volume()
        expected = sum(lattice.qe.ELECTRONS[s] for s in c.atoms.get_chemical_symbols())
        assert electrons == pytest.approx(expected, rel=0.03)


def test_springs_reproduce_the_archived_pair_vibration(page, solids):
    """Two separate sets of electronic calculations give the same pair stretch."""
    checked = 0
    for path in page[1]["paths"]:
        if path["material"].startswith("Pd"):
            continue
        c, forces, _ = solids[path["name"].rsplit("_", 1)[0]]
        k, _ = lattice.force_constants(c, forces)
        assert 1000 * lattice.pair_energy(c, path["pair"], k) == pytest.approx(
            path["gap_mev"], rel=0.02
        )
        checked += 1
    assert checked == 33


def _thermal_spread(stiffness, along, between):
    """Exact spread at 300 K in k r²/2 + a Σx⁴/4 + b Σx²y²/2, by diagonalization."""
    mass, width, points, keep = 2.01410177812, 1.5, 60, 12
    i = np.arange(1, points + 1)
    x = width * (i / (points + 1) - 0.5)
    waves = math.sqrt(2 / (points + 1)) * np.sin(np.pi * np.outer(i, i) / (points + 1))
    kinetic = waves @ np.diag(lattice.H2M / (2 * mass) * (np.pi * i / width) ** 2) @ waves
    e, u = np.linalg.eigh(kinetic + np.diag(stiffness * x**2 / 2 + along * x**4 / 4))
    e, u, one = e[:keep], u[:, :keep], np.eye(keep)
    square = u.T @ np.diag(x**2) @ u
    h = np.diag((e[:, None, None] + e[None, :, None] + e[None, None, :]).ravel())
    for a, b, c in ((square, square, one), (square, one, square), (one, square, square)):
        h += between / 2 * np.kron(np.kron(a, b), c)
    levels, states = np.linalg.eigh(h)
    weight = np.exp(-(levels - levels[0]) / lattice.KT)
    moment = np.einsum("iq,iq->q", states, np.kron(np.kron(square, one), one) @ states)
    return math.sqrt(weight @ moment / weight.sum())


def test_shallow_well_is_stable_at_its_own_spread(solids):
    """Stretched PdD0.75 is unstable for a narrow trial cloud only."""
    c, forces, _ = solids["PdD075_+0.0200"]

    def spread(width):
        k, _ = lattice.force_constants(c, forces, width)
        cov, lowest = lattice.covariance(c, lattice.images(c, k), mesh=4)
        assert lowest > 0.003
        return math.sqrt(np.diag(cov)[3 * 4 :].mean())

    with pytest.raises(lattice.Unstable):
        spread(0.12)
    width = lattice.matched_spread(c, forces)
    assert spread(width) == pytest.approx(width, abs=3e-4)
    # The matched spread rises steadily with lattice size.
    others = [lattice.matched_spread(*solids[f"PdD075_{s}"][:2]) for s in ("-0.0200", "+0.0000")]
    assert others[0] < others[1] < width < 0.2


def test_palladium_spread_matches_an_exact_solution(solids):
    c, forces, _ = solids["PdD_+0.0000"]
    # Force over displacement on the moved deuteron at the three calculated steps.
    long, short, edge = (
        -(forces[label][4] @ lattice.WAYS[way]) / length
        for label, way, length in (
            ("04-0", 0, lattice.step(c, 4)),
            ("04-0s", 0, lattice.SHORT_STEP_A),
            ("04-6e", 6, lattice.EDGE_STEP_A),
        )
    )
    a, b, d = lattice.step(c, 4) ** 2, lattice.SHORT_STEP_A**2, lattice.EDGE_STEP_A**2 / 2
    along = (long - short) / (a - b)
    stiffness = short - along * b
    between = (edge - stiffness - along * d) / d
    exact = _thermal_spread(stiffness, along, between)
    assert lattice.matched_spread(c, forces) == pytest.approx(exact, rel=0.05)
