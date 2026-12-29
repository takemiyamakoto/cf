"""Lossless numeric archives of the 20 reductions used for the restricted join."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import paired_basis, paired_study, shifted
from .paired_reduction import Reduced

_FILES = {
    (j, k, c): f"j{j}-k{k}-c{c}.npz"
    for j in paired_study.SPINS
    for k in paired_study.GRIDS
    for c in (range(6, 10) if k == 9 else (9,))
}
_FORMS = ("norm", "positive", "collision", "inverse1", "inverse2", "inverse3")
_FIELDS = ("initial_residual", "last_relative_correction", "iterations", "max_form_correction")


def _geometry(key):
    j, k, c = key
    widths = paired_basis.widths()
    trial = paired_study.Trial(grid=k, closed=c, entrance=len(widths), products=len(widths))
    return {
        "header": np.array([1, j, k, c, paired_basis.COMPACT, trial.rank(j)], dtype="<i8"),
        "widths": widths,
        "window": np.array(shifted.WINDOW),
    }


def _fold(bits):
    """Reversible compression filter. Retain differences between transposed low words."""
    i, j = np.tril_indices(bits.shape[-1], -1)
    bits[..., i, j] ^= bits[..., j, i]
    return bits


def _pack(key, u):
    arrays = _geometry(key)
    if (u.j, u.dimension) != (key[0], arrays["header"][-1]):
        raise ValueError("inconsistent reduction dimensions")
    if len(u.forms) != 2 or len(u.coefficients) != 8:
        raise ValueError("expected two forms and eight expansion terms")
    if tuple(row["form"] for row in u.checks) != _FORMS or any(
        set(row) != {"form", *_FIELDS} or (row["max_form_correction"] is None) != (i >= 3)
        for i, row in enumerate(u.checks)
    ):
        raise ValueError("inconsistent refinement checks")
    # Keep both triangles. The two-word arithmetic occasionally leaves small
    # differences between the two low words of a symmetric pair.
    matrices = np.array([*u.forms, *u.coefficients])
    if (
        matrices.dtype != np.float64
        or matrices.ndim != 4
        or matrices.shape[-1] != matrices.shape[-2]
    ):
        raise ValueError("invalid reduction matrices")
    arrays["matrix_bits"] = _fold(matrices.astype("<f8", copy=False).view("<u8"))
    arrays["energies"] = u.energies
    arrays["energy_low"] = u.energy_low
    for field in _FIELDS:
        checks = u.checks[:3] if field == "max_form_correction" else u.checks
        arrays[field] = np.array([row[field] for row in checks])
    return arrays


def _unpack(key, arrays):
    geometry = _geometry(key)
    j = key[0]
    n = (3 + j) * len(geometry["widths"])
    schema = {
        "energies": ("f8", (3,)),
        "energy_low": ("f8", (3,)),
        "matrix_bits": ("u8", (10, 2, n, n)),
        "initial_residual": ("f8", (6,)),
        "last_relative_correction": ("f8", (6,)),
        "iterations": ("i8", (6,)),
        "max_form_correction": ("f8", (3,)),
    }
    if sorted(arrays) != sorted([*schema, *geometry]):
        raise ValueError("invalid reduction archive fields")
    for name, expected in geometry.items():
        a = arrays[name]
        # geomspace can differ by a few ulps across NumPy math libraries.
        if (
            a.dtype != expected.dtype
            or a.shape != expected.shape
            or not (
                np.allclose(a, expected, rtol=5e-15, atol=0)
                if name == "widths"
                else np.array_equal(a, expected)
            )
        ):
            raise ValueError(f"incompatible reduction {name}")
    for name, (kind, shape) in schema.items():
        a = arrays[name]
        if a.dtype != np.dtype(kind) or a.shape != shape or not np.isfinite(a).all():
            raise ValueError(f"invalid reduction {name}")
    if (
        any(np.any(arrays[f] < 0) for f in _FIELDS)
        or not np.all((arrays["iterations"] >= 1) & (arrays["iterations"] <= 4))
        or np.any(arrays["last_relative_correction"] >= 2e-10)
    ):
        raise ValueError("invalid refinement checks")
    matrices = _fold(arrays["matrix_bits"].copy()).view("<f8")
    if not np.isfinite(matrices).all():
        raise ValueError("nonfinite reduction matrix")
    pairs = [tuple(a) for a in matrices]
    checks = [
        dict(
            form=form,
            initial_residual=arrays["initial_residual"][i],
            last_relative_correction=arrays["last_relative_correction"][i],
            iterations=int(arrays["iterations"][i]),
            max_form_correction=arrays["max_form_correction"][i] if i < 3 else None,
        )
        for i, form in enumerate(_FORMS)
    ]
    return Reduced(
        j,
        arrays["energies"],
        arrays["energy_low"],
        int(arrays["header"][-1]),
        tuple(pairs[:2]),
        pairs[2:],
        checks,
    )


def save(path, reductions):
    """Save a complete (J, grid, closed) mapping as one compressed NPZ per key."""
    if set(reductions) != set(_FILES):
        raise ValueError("expected the complete 20-reduction grid")
    root = Path(path)
    root.mkdir(parents=True, exist_ok=True)
    if {p.name for p in root.glob("*.npz")} - set(_FILES.values()):
        raise ValueError("unexpected NPZ file in reduction directory")
    with TemporaryDirectory(dir=root) as tmp:
        for key, name in _FILES.items():
            arrays = _pack(key, reductions[key])
            _unpack(key, arrays)
            np.savez_compressed(Path(tmp) / name, **arrays)
        for name in _FILES.values():
            (Path(tmp) / name).replace(root / name)


def load(path):
    """Read the complete reduction directory without unpickling any objects."""
    root = Path(path)
    if {p.name for p in root.glob("*.npz")} != set(_FILES.values()):
        raise ValueError("expected the complete 20-reduction grid")
    records = {}
    for key, name in _FILES.items():
        with np.load(root / name, allow_pickle=False) as z:
            if len(z.files) != len(set(z.files)):
                raise ValueError("duplicate reduction archive field")
            records[key] = _unpack(key, dict(z))
    return records
