"""Finite, square-integrable breakup pseudostates built from the S,D cluster primitives."""

from dataclasses import dataclass
from math import isqrt, sqrt

import numpy as np
from scipy.linalg import block_diag, eigh
from scipy.sparse import csr_matrix

from . import intrinsic
from . import pionless as nn


@dataclass(frozen=True)
class Spectrum:
    energies: np.ndarray  # MeV relative to free constituents
    coeff: np.ndarray  # normalized primitive coefficients, states in columns
    norm_error: float
    residual_mev: float


def _solve(state, norm, h):
    """Apply the same block metric and cutoff as the isolated bound-state solver."""
    s = len(state.s.labels)
    x = block_diag(
        nn.orthogonalizer(norm[:s, :s], intrinsic.TOL),
        nn.orthogonalizer(norm[s:, s:], intrinsic.TOL),
    )
    a = x.T @ h @ x
    values, v = eigh((a + a.T) / 2)
    c = x @ v
    # Preserve the exact input ground state and fix unobservable phases for reproducibility.
    overlaps = norm @ c
    peaks = np.argmax(abs(overlaps), axis=0)
    c *= np.sign(overlaps[peaks, np.arange(len(values))])
    if not (
        state.rank == len(values)
        and abs(values[0] - state.energy) < 1e-8
        and abs(abs(state.vector @ overlaps[:, 0]) - 1.0) < 1e-8
    ):
        raise ValueError("ground state inconsistent with the closed-channel Hamiltonian")
    values[0] = state.energy
    c[:, 0] = state.vector
    metric = norm @ c
    error = np.max(abs(c.T @ metric - np.eye(len(values))))
    residual = np.max(np.linalg.norm(x.T @ (h @ c - metric * values), axis=0))
    if not (error < 1e-7 and residual < 1e-4):
        raise ArithmeticError("inaccurate cluster pseudostates")
    return Spectrum(values, c, float(error), float(residual))


def spectra(fit, clusters, jobs=1):
    """Return the d, t, h spectra in the supplied compact ground-state primitive order."""
    d, t, h = clusters
    nd = len(d.s.labels)
    if nd not in intrinsic.COMPACT_D or jobs < 1:
        raise ValueError("expected compact deuteron and positive job count")
    b = np.array(intrinsic.COMPACT_D[nd])
    for part in (d.s, d.d):
        if part.widths.shape != (nd, 1, 1) or not np.allclose(
            part.widths[:, 0, 0], 1 / b**2, atol=0, rtol=1e-14
        ):
            raise ValueError("deuteron primitives are not in compact basis order")
    out = [_solve(d, *intrinsic._deuteron_matrices(fit, b))]
    for charge, state in enumerate((t, h)):
        nt = isqrt(len(state.s.labels) // 2)
        if nt not in intrinsic.COMPACT_T:
            raise ValueError("expected compact trimer")
        s, u = intrinsic._trimer_basis(nt, charge, intrinsic.COMPACT_T[nt])
        for active, basis, ell in ((state.s, s, 0), (state.d, u, 2)):
            reference = intrinsic._component(basis, charge, ell)
            if (
                active.widths.shape != reference.widths.shape
                or not np.allclose(active.widths, reference.widths, atol=0, rtol=1e-14)
                or not np.array_equal(active.labels, reference.labels)
                or not np.array_equal(active.axis, reference.axis)
            ):
                raise ValueError("trimer primitives are not in compact basis order")
        n, a = intrinsic._trimer_matrices(fit, charge, intrinsic.THREE_BODY, jobs, s, u)
        out.append(_solve(state, n, a))
    return tuple(out)


def _products(J, states, nd, nt):
    """Yield one contraction per internal product, before choosing relative widths."""
    d, t, h = states
    i, j = np.triu_indices(len(d.coeff))
    dd_rows = len(i)
    mult = np.where(i == j, 0.5, 1.0)
    for tier in range(1, max(nd, nt) + 1):
        if tier <= nd:
            # Exchange of the two pairs is even in the J=0,2 entrance sectors.
            # Combine both orderings of distinct primitives exactly once.
            y = d.coeff[:, tier]
            for left in range(tier + 1):
                x = d.coeff[:, left]
                weight = sqrt(3 if left == tier else 6)
                z = weight * mult * (x[i] * y[j] + x[j] * y[i])
                en = d.energies[left] + d.energies[tier]
                yield 0, z, en, "dd", left, tier, J, 0
        if tier <= nt:
            start = dd_rows
            for spin in range(1 + int(J == 2)):
                for pair, cluster in (("pt", t), ("nh", h)):
                    z = 2 * cluster.coeff[:, tier]
                    yield start, z, cluster.energies[tier], pair, 0, tier, spin, J
                    start += len(z)


def contraction(J, spectra, widths, count, *, indices=None):
    """Return extra CSR columns and per-column metadata for spinors.channel_rows.

    Rows have no primitive scale factor yet. Multiply by the spinors.elements
    scale once and append zero rows for any compact functions. An integer count
    gives the number of excitations of each species. A pair gives separate
    counts for the deuteron and the two trimers. Width indices refer to the
    full list of relative Gaussian precisions, in inverse square fm.
    """
    d, t, h = spectra
    w = np.asarray(widths, float)
    if J not in (0, 2) or w.ndim != 1 or not len(w) or not np.all(np.isfinite(w) & (w > 0)):
        raise ValueError("expected J=0 or 2 and positive finite widths")
    ix = np.arange(len(w)) if indices is None else np.asarray(indices)
    if (
        ix.ndim != 1
        or ix.dtype.kind not in "iu"
        or not len(ix)
        or np.any(ix < 0)
        or np.any(ix >= len(w))
        or len(np.unique(w[ix])) != len(ix)
    ):
        raise ValueError("expected distinct relative widths at valid indices")
    count = np.asarray(count)
    if count.shape not in ((), (2,)) or count.dtype.kind not in "iu":
        raise ValueError("expected integer or pair of excitation counts")
    nd, nt = map(int, np.broadcast_to(count, (2,)))
    if min(nd, nt) < 0 or nd >= len(d.energies) or nt >= min(len(t.energies), len(h.energies)):
        raise ValueError("excitation count outside the cluster spectrum")
    rows_per_width = len(d.coeff) * (len(d.coeff) + 1) // 2
    rows_per_width += (1 + int(J == 2)) * (len(t.coeff) + len(h.coeff))
    metadata = []
    row = []
    values = []
    ptr = [0]
    for base, vec, energy, pair, left, right, spin, ell in _products(J, spectra, nd, nt):
        threshold = float(energy - 2 * d.energies[0])
        if not threshold > 1e-3:
            raise ArithmeticError("pseudostate channel is open within the 1 keV domain")
        for k in ix:
            begin = base * len(w) + int(k) * len(vec)
            row.extend(range(begin, begin + len(vec)))
            values.extend(vec)
            ptr.append(len(row))
            metadata.append(
                dict(
                    partition=pair,
                    left=left,
                    right=right,
                    spin=spin,
                    ell=ell,
                    tier=right,
                    width_index=int(k),
                    width=float(w[k]),
                    threshold_mev=threshold,
                )
            )
    # Build the transpose from contiguous primitive blocks.
    shape = (len(metadata), rows_per_width * len(w))
    return csr_matrix((values, row, ptr), shape=shape).T.tocsr(), metadata
