"""Sensitivity to the spacing of images of a displaced D–D pair along c."""

from __future__ import annotations

import argparse
import hashlib
import shutil
from dataclasses import replace
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from . import approach, qe
from .crystals import catalog
from .study import save_csv

NAMES = ("PdD", "TiD2")
BOND = (4, 5)
MESH = (2, 2, 1)


def geometries(name):
    """Build the supercell before moving any D atoms so only one pair moves."""
    if name not in NAMES:
        raise ValueError("expected PdD or TiD2")
    base = catalog()[name]
    double = replace(base, atoms=base.atoms.repeat((1, 1, 2)))
    d = base.atoms.get_distance(*BOND)
    radii = approach.radii(d)
    for tag, distance in (
        ("reference", d),
        ("minus_036", d - 0.36),
        ("r_110", 1.10),
        ("r_060", 0.60),
    ):
        yield base, double, tag, distance, radii.index(distance)


def deck(double, r):
    """Fold the 2×2×2 half-shifted mesh into the doubled cell."""
    text = qe.input_text(approach.move(double, BOND, r), 2, offset=1, forces=True)
    if not text.endswith("2 2 2 1 1 1\n"):
        raise ValueError("unexpected k-point format")
    return text.removesuffix("2 2 2 1 1 1\n") + "2 2 1 1 1 1\n"


def compare(paths, archive):
    """Compare free energies, using a separate fixed-site reference for each size."""
    rows = []
    with ZipFile(archive) as large:
        for name in NAMES:
            with ZipFile(Path(paths) / f"{name}_+0.0000_4-5" / "pw.zip") as small:
                for base, double, tag, r, k in geometries(name):
                    key = f"{name}/{tag}"
                    original = qe.input_text(approach.move(base, BOND, r), 2, offset=1, forces=True)
                    if (
                        small.read(f"{k:02d}/pw.in") != original.encode()
                        or large.read(f"{key}/pw.in") != deck(double, r).encode()
                    ):
                        raise ValueError(f"mismatched calculation input for {key}")
                    x = approach.read_point(small.read(f"{k:02d}/cf.xml"), base, BOND, r, 2)
                    y = approach.read_point(large.read(f"{key}/cf.xml"), double, BOND, r, MESH)
                    if tag == "reference":
                        e1, e2 = x["energy_ha"], y["energy_ha"]
                    dx = (x["energy_ha"] - e1) * qe.HA_EV
                    dy = (y["energy_ha"] - e2) * qe.HA_EV
                    gx, gy = x["gradient_ev_a"], y["gradient_ev_a"]
                    rows.append(
                        dict(
                            material=name,
                            point=tag,
                            r_a=r,
                            cell_delta_ev=dx,
                            double_delta_ev=dy,
                            change_ev=dy - dx,
                            cell_slope_ev_a=gx,
                            double_slope_ev_a=gy,
                            change_slope_ev_a=gy - gx,
                            reference_mismatch_ev=(e2 - 2 * e1) * qe.HA_EV,
                            cell_energy_ha=x["energy_ha"],
                            cell_scf_error_ha=x["scf_error_ha"],
                            double_energy_ha=y["energy_ha"],
                            double_scf_error_ha=y["scf_error_ha"],
                            cell_fft="x".join(map(str, x["fft"])),
                            double_fft="x".join(map(str, y["fft"])),
                            cell_irreducible_k=x["irreducible_k"],
                            double_irreducible_k=y["irreducible_k"],
                            double_steps=y["scf_steps"],
                            qe_version=y["qe_version"],
                        )
                    )
    return rows


def generate(work, archive, pp, *, pw="pw.x", download=False):
    """Run eight single-process calculations, reusing finished runs with matching decks."""
    qe.potentials(pp, download=download)
    program = shutil.which(pw)
    if not program:
        raise FileNotFoundError("supply a Quantum ESPRESSO pw.x executable")
    folders = []
    for name in NAMES:
        for _, double, tag, r, _ in geometries(name):
            folder = Path(work) / name / tag
            folder.mkdir(exist_ok=True, parents=True)
            link = folder / "pseudo"
            if not link.exists():
                link.symlink_to(Path(pp).resolve(), target_is_directory=True)
            if link.resolve() != Path(pp).resolve():
                raise ValueError("pseudopotential directory mismatch")
            path = folder / "pw.in"
            text = deck(double, r)
            if path.exists() and path.read_text() != text:
                raise ValueError(f"mismatched input in {folder}")
            log = folder / "pw.log"
            xml = folder / "cf.xml"
            if not (
                path.exists() and xml.exists() and log.exists() and "JOB DONE." in log.read_text()
            ):
                path.write_text(text)
                qe.run_one(folder, program)
            for symbol in set(double.atoms.get_chemical_symbols()):
                saved = folder / "cf.save" / qe.upf(symbol)
                if hashlib.sha256(saved.read_bytes()).hexdigest() != qe.DIGESTS[symbol]:
                    raise ValueError("mismatched pseudopotential in restart directory")
            approach.read_point(xml.read_bytes(), double, BOND, r, MESH)
            folders.append(folder)
    Path(archive).parent.mkdir(exist_ok=True, parents=True)
    with ZipFile(archive, "w") as target:
        for folder in folders:
            for item in ("pw.in", "cf.xml"):
                path = folder / item
                target.writestr(
                    ZipInfo(path.relative_to(work).as_posix()),
                    path.read_bytes(),
                    compress_type=ZIP_DEFLATED,
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paths", type=Path, default=Path("results/nonlinear/paths"))
    parser.add_argument("--out", type=Path, default=Path("run/size"))
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--replay", type=Path, help="raw doubled-cell pw.zip")
    source.add_argument("--work", type=Path, help="run or resume eight doubled-cell SCF jobs")
    parser.add_argument("--pseudo", type=Path, default=Path("run/pseudo"))
    parser.add_argument("--pw", default="pw.x")
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    archive = args.replay
    if args.work:
        for name in NAMES:
            path = args.paths / f"{name}_+0.0000_4-5" / "pw.zip"
            if not path.is_file():
                parser.error(f"missing conventional-cell data at {path}")
        archive = args.out / "pw.zip"
        generate(args.work, archive, args.pseudo, pw=args.pw, download=args.download)
    rows = compare(args.paths, archive)
    args.out.mkdir(parents=True, exist_ok=True)
    save_csv(args.out / "comparison.csv", rows)


if __name__ == "__main__":
    main()
