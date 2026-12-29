"""Warm-started, half-shifted Quantum ESPRESSO refinements of the outer paths.

Each independent SCF starts from a *copy* of the converged charge density
at the same geometry on a coarser mesh. The portable archive contains the
input, XML, log and starting-density digest. Reproducing the initial density
requires the coarser run.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path
from xml.etree.ElementTree import fromstring
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np
import spglib

from . import approach, qe
from .study import save_csv, save_json

FILES = ("pw.in", "pw.log", "cf.xml", "seed.json")


def direct(task):
    """Indices and radii requiring actual SCFs, including FFT exceptions.

    Earlier 2³ and 4³ XML controls identify odd dense or smooth FFT axes
    incompatible with the required half-cell translations. Recheck both
    grids in the new XML before deriving any extension.
    """
    _, c, strain, pair, _ = task
    r = approach.radii(c.atoms.get_distance(*pair))
    full = (
        (c.name == "YD2" and strain <= 0)
        or c.name == "ZrD15"
        or (c.name.startswith(("Ti", "Zr")) and strain == 0.02)
    )
    return enumerate(r if full else r[:-2])


def storage(mesh):
    """Keep large multi-k wavefunctions on scratch rather than in RAM."""
    return "medium" if mesh >= 10 else "nowf"


def input_text(c, pair, r, mesh):
    deck = qe.input_text(approach.move(c, pair, r), mesh, offset=1, forces=True)
    return deck.replace("disk_io='low'", f"disk_io='{storage(mesh)}'").replace(
        "conv_thr=", "startingpot='file', conv_thr="
    )


def _fits(m, t, grid):
    """D M D^-1 and D t must be integral for D = diag(FFT dimensions)."""
    d = np.asarray(grid)
    return bool(
        np.all(d > 0)
        and np.all(m * d[:, None] % d == 0)
        and np.max(abs(t * d - np.rint(t * d))) < 1e-8
    )


def _mapping(c, pair, source, r):
    """Find an isometry carrying both the sites and the moving pair to the target."""
    a = c.atoms
    i, j = pair
    cell = a.cell.array
    q = a.get_scaled_positions(wrap=False)
    start = approach.move(c, pair, source["r_a"]).get_scaled_positions(wrap=False)
    end = approach.move(c, pair, r).get_scaled_positions(wrap=False)
    group = spglib.get_symmetry((cell, q, a.numbers), symprec=1e-6)
    axis = (a.positions[j] - a.positions[i]) / a.get_distance(i, j)
    options = []
    for m, t in zip(group["rotations"], group["translations"], strict=True):
        # M^-T maps the shifted reciprocal mesh to itself iff M^T 1 = 1 mod 2.
        if not np.all(m.sum(axis=0) % 2 == 1):
            continue
        t = np.round(t, 12) % 1
        rot = np.round(cell.T @ m @ np.linalg.inv(cell.T), 12)
        if np.max(abs(rot.T @ rot - np.eye(3))) > 1e-10:
            continue
        delta = (q @ m.T + t)[:, None, :] - q[None, :, :]
        matches = (np.linalg.norm((delta - np.rint(delta)) @ cell, axis=2) < 1e-8) & (
            a.numbers[:, None] == a.numbers[None, :]
        )
        if not (np.all(matches.sum(0) == 1) and np.all(matches.sum(1) == 1)):
            continue
        perm = matches.argmax(1)
        if set(perm[[i, j]]) != {i, j}:
            continue
        delta = start @ m.T + t - end[perm]
        if np.linalg.norm((delta - np.rint(delta)) @ cell) > 1e-8:
            continue
        swap = perm[i] == j
        if np.linalg.norm(rot @ axis - (axis if swap else -axis)) > 1e-10:
            continue
        dense = _fits(m, t, source["fft"])
        smooth = _fits(m, t, source["fft_smooth"])
        # Deterministic choice independent of the order returned by spglib.
        key = (not dense, not smooth, *m.flat, *t)
        mapping = dict(
            rotation=m.tolist(),
            translation=t.tolist(),
            permutation=perm.tolist(),
            dense=dense,
            smooth=smooth,
        )
        forces = np.asarray(source["pair_forces_ev_a"]) @ rot.T
        options.append((key, mapping, forces[::-1] if swap else forces))
    if not options:
        raise ValueError("no species-, pair- and k-mesh-preserving extension map")
    _, mapping, forces = min(options, key=lambda row: row[0])
    if abs((forces[0] - forces[1]) @ axis / 2 + source["gradient_ev_a"]) > 1e-9:
        raise ValueError("mapped pair force does not reverse the path gradient")
    return mapping, forces


def _extend(c, pair, points, index, r):
    source = points[index]
    symmetry, forces = _mapping(c, pair, source, r)
    if not (symmetry["dense"] and symmetry["smooth"]):
        raise ValueError("symmetry breaks an FFT grid, independent extension required")
    return dict(
        kind="symmetry",
        source_index=index,
        symmetry=symmetry,
        r_a=r,
        energy_ha=source["energy_ha"],
        delta_ev=source["delta_ev"],
        gradient_ev_a=-source["gradient_ev_a"],
        pair_forces_ev_a=forces.tolist(),
        smearing_term_ha=source["smearing_term_ha"],
        ewald_ha=source["ewald_ha"],
    )


def _smooth(root):
    grid = root.find("output/basis_set/fft_smooth")
    return [int(grid.get(f"nr{k}")) for k in (1, 2, 3)]


def _comparison(task, mesh, k, j, start, end):
    name, c, _, pair, _ = task
    symmetry, forces = _mapping(c, pair, start, end["r_a"])
    return dict(
        name=name,
        mesh=mesh,
        source_index=k,
        target_index=j,
        dense=symmetry["dense"],
        smooth=symmetry["smooth"],
        eligible=symmetry["dense"] and symmetry["smooth"],
        error_ev=abs(start["energy_ha"] - end["energy_ha"]) * qe.HA_EV,
        slope_error_ev_a=abs(start["gradient_ev_a"] + end["gradient_ev_a"]),
        force_error_ev_a=float(np.max(abs(forces - end["pair_forces_ev_a"]))),
    )


def independent_checks(task, record):
    """Quantify the symmetry error only where both new SCFs exist."""
    points = record["points"]
    for k, j in ((1, len(points) - 2), (2, len(points) - 1)):
        if points[j]["kind"] == "scf":
            yield _comparison(task, record["mesh"], k, j, points[k], points[j])


def controls(source=Path("results/nonlinear")):
    """Compare transformations with independent SCFs on all earlier meshes."""
    for label, mesh, *task in approach.datasets():
        name, c, _, pair, _ = task
        with ZipFile(Path(source) / label / name / "pw.zip") as raw:
            radii = approach.radii(c.atoms.get_distance(*pair))
            n = len(list(direct(task)))
            for k, j in ((1, len(radii) - 2), (2, len(radii) - 1)):
                xml = raw.read(f"{k:02d}/cf.xml")
                start = approach.read_point(xml, c, pair, radii[k], mesh)
                start["fft_smooth"] = _smooth(fromstring(xml))
                end = approach.read_point(raw.read(f"{j:02d}/cf.xml"), c, pair, radii[j], mesh)
                row = _comparison(task, mesh, k, j, start, end)
                if row["eligible"] != (j >= n):
                    raise ValueError(f"direct schedule differs from FFT controls for {name}")
                yield row


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _check_upf(folder, c):
    for s in set(c.atoms.get_chemical_symbols()):
        if _digest((folder / qe.upf(s)).read_bytes()) != qe.DIGESTS[s]:
            raise ValueError(f"pseudopotential mismatch for {s} in {folder}")


def _xml(folder):
    # disk_io='nowf' can omit the top-level cf.xml copy.
    schema = folder / "cf.save/data-file-schema.xml"
    alias = folder / "cf.xml"
    if not schema.exists():
        return alias.read_bytes()
    data = schema.read_bytes()
    if alias.exists() and not alias.samefile(schema) and alias.read_bytes() != data:
        raise ValueError(f"conflicting XML files in {folder}")
    return data


def _raw(folder, c):
    _check_upf(folder / "pseudo", c)
    return {f: _xml(folder) if f == "cf.xml" else (folder / f).read_bytes() for f in FILES}


def _point(c, pair, r, mesh, raw):
    if raw["pw.in"] != input_text(c, pair, r, mesh).encode():
        raise ValueError("wrong refined input geometry or electronic parameters")
    seed = json.loads(raw["seed.json"])
    if not (
        isinstance(seed, dict)
        and set(seed) == {"mesh", "sha256"}
        and type(seed["mesh"]) is int
        and 2 <= seed["mesh"] < mesh
        and isinstance(seed["sha256"], str)
        and re.fullmatch(r"[0-9a-f]{64}", seed["sha256"])
    ):
        raise ValueError("invalid starting-density mesh or SHA-256")
    log = raw["pw.log"].decode()
    if (
        log.count("JOB DONE.") != 1
        or not re.search(
            r"The initial density is read from file\s*:\s*\./cf.save/charge-density", log
        )
        or any(f"./pseudo/{qe.upf(s)}" not in log for s in set(c.atoms.get_chemical_symbols()))
    ):
        raise ValueError("incomplete SCF, missing warm start or pseudopotential in pw.log")
    xml = raw["cf.xml"]
    root = fromstring(xml)
    species = root.findall("input/atomic_species/species")
    if (
        root.findtext("input/control_variables/disk_io") != storage(mesh)
        or root.findtext("input/control_variables/calculation") != "scf"
        or root.findtext("input/control_variables/forces") != "true"
        or float(root.findtext("input/electron_control/conv_thr")) != 5e-8
        or {s.get("name"): s.findtext("pseudo_file") for s in species}
        != {s: qe.upf(s) for s in c.atoms.get_chemical_symbols()}
    ):
        raise ValueError("unexpected XML control settings or pseudopotential")
    point = approach.read_point(xml, c, pair, r, mesh)
    energies = re.findall(r"^!\s+total energy\s*=\s*(\S+)\s+Ry", log, re.M)
    if len(energies) != 1 or not abs(float(energies[0]) - 2 * point["energy_ha"]) < 1e-8:
        raise ValueError("inconsistent log and XML energies")
    if not (0 <= point["scf_error_ha"] and 1 <= point["scf_steps"] <= 100):
        raise ValueError("invalid SCF residual or iteration count")
    point.update(kind="scf", seed=seed, fft_smooth=_smooth(root))
    json.dumps(point, allow_nan=False)
    return point


def read_point(folder, c, pair, r, mesh):
    """Validate one completed warm start before skipping it on resume."""
    return _point(c, pair, r, mesh, _raw(Path(folder), c))


def _build(task, mesh, files):
    _, c, strain, pair, count = task
    distance = c.atoms.get_distance(*pair)
    radii = approach.radii(distance)
    points = []
    for k, r in direct(task):
        point = _point(c, pair, r, mesh, {f: files[f"{k:02d}/{f}"] for f in FILES})
        points.append(point)
        point["delta_ev"] = (point["energy_ha"] - points[0]["energy_ha"]) * qe.HA_EV
    if len(points) < len(radii):
        for index, r in enumerate(radii[-2:], 1):
            points.append(_extend(c, pair, points, index, r))
    record = dict(
        material=c.name,
        strain=strain,
        pair=list(pair),
        multiplicity=count,
        reference_a=distance,
        mesh=mesh,
        offset=[1, 1, 1],
        volume_a3=c.atoms.get_volume(),
        pseudopotentials={qe.upf(s): qe.DIGESTS[s] for s in set(c.atoms.get_chemical_symbols())},
        points=points,
    )
    json.dumps(record, allow_nan=False)
    return record


def _gather(task, mesh, work):
    path = Path(work) / f"k{mesh}" / task[0]
    return {
        f"{k:02d}/{key}": data
        for k, _ in direct(task)
        for key, data in _raw(path / f"{k:02d}", task[1]).items()
    }


def surface(task, mesh, work):
    """Validate raw results and return an outer record suitable for inner.Surface."""
    return _build(task, mesh, _gather(task, mesh, work))


def _metadata(task, mesh, files):
    return dict(
        name=task[0],
        mesh=mesh,
        direct=[k for k, _ in direct(task)],
        sha256={key: _digest(data) for key, data in files.items()},
    )


def archive(task, mesh, work, out):
    """Write only genuine SCFs to pw.zip. Mark mapped points in surface.json."""
    files = _gather(task, mesh, work)
    record = _build(task, mesh, files)
    folder = Path(out) / f"k{mesh}" / task[0]
    folder.mkdir(parents=True, exist_ok=True)
    files["metadata.json"] = json.dumps(_metadata(task, mesh, files), sort_keys=True).encode()
    # The JSON is the completion marker. Never leave a truncated marker
    # after a pressure stop. The scan lock permits just one writer.
    with ZipFile(folder / "pw.zip.tmp", "w") as zipped:
        for key, data in files.items():
            zipped.writestr(ZipInfo(key), data, compress_type=ZIP_DEFLATED)
    save_json(folder / "surface.json.tmp", record)
    (folder / "pw.zip.tmp").replace(folder / "pw.zip")
    (folder / "surface.json.tmp").replace(folder / "surface.json")
    return record


def verify(task, mesh, out):
    """Independently rebuild mapped points, forces and energies from the archive."""
    folder = Path(out) / f"k{mesh}" / task[0]
    expected = {f"{k:02d}/{key}" for k, _ in direct(task) for key in FILES}
    with ZipFile(folder / "pw.zip") as zipped:
        if sorted(zipped.namelist()) != sorted(expected | {"metadata.json"}):
            raise ValueError("unexpected, duplicate or missing SCF archive entries")
        files = {key: zipped.read(key) for key in expected}
        if json.loads(zipped.read("metadata.json")) != _metadata(task, mesh, files):
            raise ValueError("inconsistent mesh or SCF archive checksums")
    record = _build(task, mesh, files)
    if json.loads((folder / "surface.json").read_text()) != record:
        raise ValueError("surface differs from the archived SCFs")
    return record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("archive", "verify", "controls"))
    parser.add_argument("--work", type=Path, default=Path("scratch/refine"))
    parser.add_argument("--out", type=Path, default=Path("results/refined"))
    parser.add_argument("--source", type=Path, default=Path("results/nonlinear"))
    parser.add_argument("--name", action="append", help="exact path name, repeatable")
    parser.add_argument("--mesh", type=int, action="append", help="override 6³ Pd / 4³ other")
    parser.add_argument("--checks", type=Path, help="CSV of independent extension controls")
    args = parser.parse_args(argv)
    checks = []
    if args.mode == "controls":
        if args.name or args.mesh:
            parser.error("controls covers the entire earlier study")
        checks = list(controls(args.source))
        print(f"{len(checks)} independent controls, {sum(r['eligible'] for r in checks)} eligible")
    else:
        tasks = {t[0]: t for t in approach.paths()}
        names = args.name or tasks
        if set(names) - tasks.keys():
            parser.error("unknown constrained path")
        for name in names:
            task = tasks[name]
            default = 6 if task[1].name in ("PdD", "PdD075") else 4
            for mesh in args.mesh or [default]:
                if args.mode == "archive":
                    archive(task, mesh, args.work, args.out)
                record = verify(task, mesh, args.out)
                checks.extend(independent_checks(task, record))
                count = sum(p["kind"] == "scf" for p in record["points"])
                print(f"k{mesh} {name} {count} direct SCFs, {len(record['points'])} points")
    if args.checks:
        if not checks:
            parser.error("selected paths have no independent extensions")
        args.checks.parent.mkdir(parents=True, exist_ok=True)
        save_csv(args.checks, checks)


if __name__ == "__main__":
    main()
