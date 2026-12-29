"""Charge redistribution along a constrained, fixed-midpoint D–D path.

All fields are electron *number* densities per Å³. See docs/redistribution.md.
"""

from __future__ import annotations

import hashlib
import os
import shutil
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from . import qe
from .study import save_json

PLOTS = (0, 9)
RADIUS_A = 0.5


def pp_input(number):
    if number not in PLOTS:
        raise ValueError("Expected total or deformation density")
    return f"""&INPUTPP
 prefix='cf', outdir='./', filplot='charge{number}.dat', plot_num={number}
/
"""


def postprocess(folder, exe="pp.x"):
    """Create the two native pp.x volumetric files. Resume matching completed runs."""
    folder = Path(folder)
    env = {
        **os.environ,
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1",
    }
    xml = (folder / "cf.xml").read_bytes()
    for number in PLOTS:
        stem = f"charge{number}"
        data = folder / f"{stem}.dat"
        log = folder / f"{stem}.log"
        deck = folder / f"{stem}.in"
        marker = folder / f"{stem}.complete"
        text = pp_input(number)
        digest = hashlib.sha256(xml + text.encode()).hexdigest()
        if (
            marker.exists()
            and marker.read_text() == digest
            and data.is_file()
            and data.stat().st_size > 0
            and log.exists()
            and "JOB DONE." in log.read_text()
        ):
            continue
        program = shutil.which(str(exe))
        if not program:
            raise FileNotFoundError(f"Could not find pp.x at {exe}")
        marker.unlink(missing_ok=True)
        deck.write_text(text)
        with log.open("w") as stream:
            subprocess.run(
                [str(Path(program).absolute()), "-in", deck.name],
                cwd=folder,
                env=env,
                stdout=stream,
                stderr=subprocess.STDOUT,
                check=True,
            )
        if "JOB DONE." not in log.read_text() or not data.stat().st_size:
            raise RuntimeError(f"Failed {stem} postprocessing in {folder}")
        marker.write_text(digest)


def _metadata(folder):
    """Read just the cell and electron count, independent of the k-point layout."""
    from xml.etree.ElementTree import parse

    root = parse(folder / "cf.xml").getroot()
    result = root.find("output")
    if (
        root.findtext("exit_status") != "0"
        or result is None
        or result.findtext("convergence_info/scf_conv/convergence_achieved") != "true"
    ):
        raise ValueError(f"Expected a converged SCF in {folder}")
    atoms = result.find("atomic_structure")
    sites = atoms.findall("atomic_positions/atom")
    cell = np.array([v.text.split() for v in atoms.find("cell")], float) * qe.BOHR_A
    positions = np.array([site.text.split() for site in sites], float) * qe.BOHR_A
    symbols = [site.get("name") for site in sites]
    electrons = float(result.findtext("band_structure/nelec"))
    if electrons != sum(qe.ELECTRONS[s] for s in symbols):
        raise ValueError("Expected a neutral cell")
    return cell, positions, symbols, electrons


def _read_field(folder, number, cell, positions, symbols):
    """Read QE's native ibrav=0 filplot file. The fastest-varying index is x."""
    with (folder / f"charge{number}.dat").open() as stream:
        next(stream)
        dims = list(map(int, next(stream).split()))
        shape = tuple(dims[:3])
        if dims[:3] != dims[3:6] or dims[6] != len(symbols):
            raise ValueError("Wrong atom count or padded charge mesh")
        ibrav, scale, *_ = map(float, next(stream).split())
        if ibrav != 0:
            raise ValueError("Use explicit cell vectors")
        alat = scale * qe.BOHR_A
        axes = np.array([next(stream).split() for _ in range(3)], float) * alat
        if not np.allclose(cell, axes, rtol=0, atol=1e-7):
            raise ValueError("Charge field and XML cells disagree")
        if int(next(stream).split()[-1]) != number:
            raise ValueError("Unexpected pp.x field")
        types = {}
        for _ in range(dims[7]):
            index, name, _ = next(stream).split()
            types[index] = name
        for n, (position, symbol) in enumerate(zip(positions, symbols, strict=True), start=1):
            index, *xyz, species = next(stream).split()
            if (
                int(index) != n
                or types[species] != symbol
                or not np.allclose(np.asarray(xyz, float) * alat, position, rtol=0, atol=1e-7)
            ):
                raise ValueError("Charge field and XML ions disagree")
        values = np.fromstring(stream.read(), dtype=float, sep=" ")
    if not np.all(np.isfinite(values)) or len(values) != np.prod(shape):
        raise ValueError("Invalid or truncated charge mesh")
    return values.reshape(shape, order="F") / qe.BOHR_A**3


def _grid(folder):
    from xml.etree.ElementTree import parse

    grid = parse(folder / "cf.xml").find("output/basis_set/fft_grid")
    return tuple(int(grid.get(f"nr{axis}")) for axis in (1, 2, 3))


@lru_cache(maxsize=8)
def _radial_table(symbol, text, size):
    """Spherical transforms of atomic reference densities in the pinned UPFs."""
    from xml.etree.ElementTree import fromstring

    if hashlib.sha256(text).hexdigest() != qe.DIGESTS[symbol]:
        raise ValueError(f"Unexpected UPF for {symbol}")
    upf = fromstring(text)
    r, jacobian, radial = (
        np.fromstring(upf.findtext(node), sep=" ")
        for node in ("PP_MESH/PP_R", "PP_MESH/PP_RAB", "PP_RHOATOM")
    )
    # End at the first radial point beyond 10 bohr, rounding down to an
    # odd sample count for composite Simpson integration, as in QE.
    n = int(np.searchsorted(r, 10.0, side="right")) + 1
    n -= 1 - n % 2
    weights = np.ones(n)
    weights[1::2] = 4
    weights[2:-1:2] = 2
    weights *= radial[:n] * jacobian[:n] / 3
    # q in 1/bohr. PP_RHOATOM already includes the spherical volume factor.
    table = np.sinc(np.outer(np.arange(size) / (100 * np.pi), r[:n])) @ weights
    return table


def _reference_g(folder, wavevectors, miller, fractional, symbols):
    """Sum spherical atom form factors at the actual sites in this calculation."""
    q = np.linalg.norm(miller @ wavevectors, axis=1) * 100
    index = np.floor(q).astype(int)
    # Cache 0.01 bohr⁻¹ tables with enough slack to cover neighboring cells.
    size = 500 * (1 + int((np.max(index) + 3) // 500))
    t = q - index
    basis = [np.prod([(t - k) / (j - k) for k in range(4) if k != j], axis=0) for j in range(4)]
    reference = np.zeros(len(miller), dtype=complex)
    for symbol in sorted(set(symbols)):
        text = (folder / "cf.save" / qe.upf(symbol)).read_bytes()
        table = _radial_table(symbol, text, size)
        form = sum(b * table[index + j] for j, b in enumerate(basis))
        sites = fractional[np.array(symbols) == symbol]
        structure = sum(np.exp(-2j * np.pi * (miller @ s)) for s in sites)
        reference += form * structure
    return reference


def _synthesize(miller, coefficients, grid):
    if np.any(np.max(np.abs(miller), axis=0) * 2 >= grid):
        raise ValueError("Reciprocal indices exceed the FFT mesh")
    reciprocal = np.zeros(grid, dtype=complex)
    reciprocal[tuple(miller.T)] = coefficients
    realspace = np.fft.ifftn(reciprocal, norm="forward")
    if not np.all(np.isfinite(realspace)) or np.max(np.abs(realspace.imag)) > 1e-8:
        raise ValueError("Invalid real-space charge density")
    return realspace.real.copy()


def _restart_fields(folder, cell, positions, symbols, grid):
    """Recover both pp.x fields directly from the saved spin-degenerate SCF."""
    try:
        import h5py
    except ImportError as exc:
        raise ImportError("Install h5py for QE restart postprocessing") from exc

    with h5py.File(folder / "cf.save" / "charge-density.hdf5", "r") as dataset:
        if dataset.attrs["nspin"] != 1 or dataset.attrs["gamma_only"].strip() != b".FALSE.":
            raise ValueError("Expected the full, spin-degenerate QE charge grid")
        count = int(dataset.attrs["ngm_g"])
        indices = dataset["MillerIndices"]
        miller = indices[:]
        wavevectors = np.array([indices.attrs[f"bg{i}"] for i in (1, 2, 3)])
        density = dataset["rhotot_g"][:].astype(float, copy=False).view(np.complex128)
    if miller.shape != (count, 3) or len(density) != count:
        raise ValueError("Incomplete QE charge-density restart")
    inv = np.linalg.inv(cell)
    if not np.allclose(wavevectors, 2 * np.pi * qe.BOHR_A * inv.T, rtol=1e-7, atol=1e-8):
        raise ValueError("Restart and XML lattices disagree")
    density /= qe.BOHR_A**3
    atomic = _reference_g(folder, wavevectors, miller, positions @ inv, symbols)
    deformation = density - atomic / abs(np.linalg.det(cell))
    return _synthesize(miller, density, grid), _synthesize(miller, deformation, grid)


def _pp_fields(folder, cell, positions, symbols, grid):
    from scipy.signal import resample

    fields = []
    for number in PLOTS:
        values = _read_field(folder, number, cell, positions, symbols)
        if values.shape != _grid(folder):
            raise ValueError("Density mesh and XML disagree")
        for axis, n in enumerate(grid):
            if values.shape[axis] != n:
                values = resample(values, n, axis=axis)
        fields.append(values)
    return tuple(fields)


def compare(folder):
    """Compare every FFT node of both fields against QE's native pp.x output."""
    folder = Path(folder)
    args = folder, *_metadata(folder)[:3], _grid(folder)
    direct = _restart_fields(*args)
    native = _pp_fields(*args)
    metrics = dict(grid=list(args[-1]))
    for key, a, b in zip(("density", "deformation"), direct, native, strict=True):
        error = a - b
        metrics[f"{key}_max_e_a3"] = float(np.max(np.abs(error)))
        metrics[f"{key}_rms_e_a3"] = float(np.sqrt(np.mean(error**2)))
    return metrics


def _geometry(metadata, pair, shift, reference):
    cell, start, symbols, electrons = metadata[reference]
    i, j = pair
    if (
        i == j
        or min(i, j) < 0
        or max(i, j) >= len(symbols)
        or symbols[i] != "H"
        or symbols[j] != "H"
    ):
        raise ValueError("Expected two distinct deuterons")
    if np.shape(shift) != (3,) or not np.array_equal(np.rint(shift), shift):
        raise ValueError("Expected an integer translation vector")
    vector = start[j] + shift @ cell - start[i]
    center = start[i] + vector / 2
    direction = vector / np.linalg.norm(vector)
    inv = np.linalg.inv(cell)
    radii = []
    for axes, positions, names, count in metadata:
        if names != symbols or count != electrons or not np.allclose(cell, axes, atol=1e-8, rtol=0):
            raise ValueError("Inconsistent crystal along compression path")
        # Track each ion relative to its own original site. The shortest bond
        # at a larger separation may belong to a different periodic image.
        delta = (positions - start) @ inv
        moved = (delta - np.rint(delta)) @ cell
        dr = (moved[j] - moved[i]) @ direction
        expected = np.zeros_like(moved)
        expected[i], expected[j] = -direction * dr / 2, direction * dr / 2
        r = np.linalg.norm(vector) + dr
        if r <= 0 or not np.allclose(expected, moved, atol=1e-7, rtol=0):
            raise ValueError("Only a symmetric change of the chosen bond is supported")
        radii.append(float(r))
    return np.array(radii), center, direction


def _sphere_weights(shape, cell, center, radius=RADIUS_A):
    """Integral of the periodic Fourier interpolant over the fixed spherical probe."""
    from scipy.special import spherical_jn

    reciprocal = 2 * np.pi * np.linalg.inv(cell).T
    if np.max(np.linalg.norm(reciprocal, axis=1)) * radius >= np.pi:
        raise ValueError("Sphere does not fit in the cell")
    indices = np.meshgrid(*(np.fft.fftfreq(n) * n for n in shape), indexing="ij", sparse=True)
    q2 = sum(sum(h * v for h, v in zip(indices, col)) ** 2 for col in reciprocal.T)
    z = radius * np.sqrt(q2)
    factor = np.divide(3 * spherical_jn(1, z), z, out=np.ones_like(z), where=z != 0)
    phase = sum(h * v for h, v in zip(indices, center @ np.linalg.inv(cell)))
    volume = 4 * np.pi * radius**3 / 3
    return volume * np.fft.ifftn(factor * np.exp(-2j * np.pi * phase)).real


def _bracket(radii, reference):
    if np.min(np.diff(np.sort(radii)), initial=np.inf) < 1e-6:
        raise ValueError("Duplicate separation")
    relative = radii - radii[reference]
    if not (np.min(relative) < 0 < np.max(relative)):
        raise ValueError("Include both shorter and longer bonds for a centered derivative")
    lo = int(np.argmax(np.where(relative < 0, relative, -np.inf)))
    hi = int(np.argmin(np.where(relative > 0, relative, np.inf)))
    if abs(relative[lo] + relative[hi]) > 1e-6:
        raise ValueError("Use equally spaced points around equilibrium")
    return lo, hi


def archive(folders, out, pair, shift=(0, 0, 0), *, reference=0, restart=False):
    """Summarize pp.x grids in path order. The reference is the original crystal."""
    folders = list(map(Path, folders))
    if not 0 <= reference < len(folders):
        raise ValueError("Invalid reference index")
    metadata = [_metadata(folder) for folder in folders]
    radii, center, direction = _geometry(metadata, pair, shift, reference)
    lo, hi = _bracket(radii, reference)
    cell, _, _, electrons = metadata[reference]
    volume = abs(np.linalg.det(cell))
    x = np.linspace(-2, 2, 161)

    # QE may choose different FFT shapes after symmetry is broken. Synthesize
    # on the largest dimensions in the path, retaining every Fourier component.
    grids = [_grid(folder) for folder in folders]
    grid = tuple(map(max, zip(*grids, strict=True)))
    reader = _restart_fields if restart else _pp_fields

    def load(i):
        return reader(folders[i], *metadata[i][:3], grid)

    n0, d0 = load(reference)
    brackets = {i: load(i) for i in (lo, hi)}
    slope = (brackets[hi][1] - brackets[lo][1]) / (radii[hi] - radii[lo])
    weights = _sphere_weights(n0.shape, cell, center)
    points = ((center + x[:, None] * direction) @ np.linalg.inv(cell) * n0.shape).T
    profiles, records = [], []

    def integral(field):
        return float(volume * np.mean(field))

    def magnitude(field):
        return 0.5 * integral(np.abs(field))

    def sphere(field):
        return float(np.sum(weights * field))

    for i, r in enumerate(radii):
        if i == reference:
            n, d = n0, d0
        elif i in brackets:
            n, d = brackets.pop(i)
        else:
            n, d = load(i)
        dn, dd = n - n0, d - d0
        residual = dd - (r - radii[reference]) * slope
        if abs(integral(n) - electrons) > 1e-5 or abs(integral(dd)) > 1e-5:
            raise ValueError(f"Charge conservation failed in {folders[i]}")
        records.append(
            dict(
                distance_a=float(r),
                electrons=electrons,
                integrated_e=integral(n),
                deformation_offset_e=integral(d),
                moved_e=magnitude(dn),
                redistributed_e=magnitude(dd),
                nonlinear_e=magnitude(residual),
                sphere_e=sphere(n),
                sphere_change_e=sphere(dn),
                sphere_redistributed_e=sphere(dd),
                sphere_nonlinear_e=sphere(residual),
            )
        )
        profiles.append([map_coordinates(a, points, order=3, mode="grid-wrap") for a in [n, d]])

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    arrays = np.array(profiles)
    np.savez_compressed(
        out / "profiles.npz",
        x_a=x,
        distance_a=radii,
        density_e_a3=arrays[:, 0],
        deformation_e_a3=arrays[:, 1],
    )
    save_json(
        out / "charge.json",
        dict(
            points=records,
            pair=list(map(int, pair)),
            shift=list(map(int, shift)),
            reference=reference,
            derivative_indices=[lo, hi],
            cell_a=cell.tolist(),
            probe_radius_a=RADIUS_A,
            center_a=center.tolist(),
            direction=direction.tolist(),
            grid=list(n0.shape),
            native_grids=grids,
            source="restart" if restart else "pp.x",
        ),
    )
    return records
