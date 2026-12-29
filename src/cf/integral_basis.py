"""Dense blocks for contracting full finite cluster spectra in a fixed order."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix, hstack

from . import continuum, expanded, spinor_study, spinors


@dataclass
class BasisMap:
    size: int
    raw: int
    blocks: list
    metadata: list

    def left(self, array):
        """Apply X.T to the leading channel axis, with one GEMM per radial block."""
        if array.ndim != 2 or array.shape[0] != self.raw:
            raise ValueError("invalid primitive dimension")
        out = np.empty((self.size, array.shape[1]))
        for rows, columns, mat in self.blocks:
            out[columns] = mat @ array[rows]
        return out

    def apply(self, matrix, scale):
        """Rotate the channel part and scale the compact columns exactly once."""
        p = self.raw
        if matrix.shape != (len(scale), len(scale)) or len(scale) < p:
            raise ValueError("wrong matrix size")
        q = len(scale) - p
        m = self.size
        result = np.empty((m + q, m + q))
        top = self.left(matrix[:p, :p])
        a = self.left(np.ascontiguousarray(top.T))
        result[:m, :m] = 0.5 * (a + a.T)
        if q:
            result[:m, m:] = self.left(np.ascontiguousarray(matrix[p:, :p].T)) * scale[p:]
            result[m:, :m] = result[:m, m:].T
            result[m:, m:] = matrix[p:, p:] * (scale[p:, None] * scale[None, p:])
        return result


def mapping(j, states, spec, scale, widths=None, radii=expanded.RADII):
    """Open columns, then complete closed multiplets in relative width order."""
    w = spinor_study.radial_widths() if widths is None else widths
    rows = list(spinors.channel_rows(j, states, w))
    p = len(rows)
    ground = csr_matrix(
        ([r[4] for r in rows], (np.arange(p), [r[3] for r in rows])),
        shape=(p, (3 + j) * len(w)),
    )
    counts = tuple(len(c.energies) - 1 for c in spec[:2])
    extra, meta = continuum.contraction(j, spec, w, counts, indices=radii)
    order = np.arange(len(meta)).reshape(-1, len(radii)).T.ravel()
    x = hstack((ground, extra[:, order]), format="csr").multiply(scale[:p, None]).tocsr()
    blocks = []
    covered = np.zeros(x.shape[1], int)
    bounds = ground.tocsc().indptr
    for k in range(ground.shape[1]):
        start, end = bounds[k : k + 2]
        ids = slice(start, end)
        a = x[ids]
        cols = np.unique(a.indices)
        covered[cols] += 1
        blocks.append((ids, cols, np.ascontiguousarray(a[:, cols].toarray().T)))
    if not np.all(covered == 1) or len(scale) < p:
        raise ValueError("overlapping, empty or missing radial block")
    return BasisMap(x.shape[1], p, blocks, [meta[i] for i in order])


def primitives(j, states, size):
    channels = list(spinors.channel_rows(j, states, spinor_study.radial_widths()))
    return channels + list(spinors.compact_rows(j, size, (3 + j) * 15))


def identity(row):
    """A primitive is independent of the eigenvector contraction coefficient."""
    a, label, axes, *_ = row
    return label, a.tobytes(), np.asarray(axes, dtype=float).tobytes()


def assemble(j, states, spec, scale, lower, indices=None):
    if indices is not None:
        scale = scale[indices]
    m = mapping(j, states, spec, scale)

    def component(a):
        if indices is not None:
            a = a[np.ix_(indices, indices)]
        mat = a + a.T
        mat[np.diag_indices(len(a))] *= 0.5
        return m.apply(mat, scale)

    n = component(lower[:, :, 0])
    h = component(lower[:, :, 1])
    return n, h, spinor_study.radial_widths(), np.array([c.energy for c in states]), m.metadata


def add_open(j, states, spec, base, scale, new, widths):
    """Contract newly inserted ground-channel primitives against all old products."""
    n, h, w, e, metadata = base
    rows = list(spinors.channel_rows(j, states, widths))
    p = len(scale) - len(rows)
    old = mapping(j, states, spec, scale[:p], w)
    g = csr_matrix(
        (np.array([r[4] for r in rows]) * scale[p:], (np.arange(len(rows)), [r[3] for r in rows])),
        shape=(len(rows), (3 + j) * len(widths)),
    )
    m = len(w) * (3 + j)
    ids = np.r_[
        np.c_[
            np.arange(m).reshape(3 + j, -1), len(n) + np.arange(g.shape[1]).reshape(3 + j, -1)
        ].ravel(),
        m : len(n),
    ]

    def add(a, r):
        cross = g.T @ r[:, :p]
        b = old.left(np.ascontiguousarray(cross[:, : old.raw].T))
        c = cross[:, old.raw :] * scale[None, old.raw : p]
        d = np.vstack([b, c.T])
        block = r[:, p:] + np.tril(r[:, p:], -1).T
        f = g.T @ block @ g
        y = np.block([[a, d], [d.T, 0.5 * (f + f.T)]])
        return y[np.ix_(ids, ids)]

    return add(n, new[:, :, 0]), add(h, new[:, :, 1]), np.r_[w, widths], e, metadata


def union(j, levels, size):
    """Form the union once. Appended angular products can interleave old ones."""
    rows = []
    positions = {}
    indices = []
    for _, states, _ in levels:
        ix = []
        for row in primitives(j, states, size):
            key = identity(row)
            if key not in positions:
                positions[key] = len(rows)
                rows.append(row)
            ix.append(positions[key])
        if len(set(ix)) != len(ix) or len(ix) != len(rows):
            raise ValueError("intrinsic levels must be nested with distinct primitives")
        indices.append(np.array(ix))
    return rows, indices


def hybrid(j, fit, rows, jobs, *, start=0, all_wide=False):
    """Two-word calculations for all dd × dd products and mixed elsewhere."""
    if all_wide:
        return spinors.elements(rows, j, fit, jobs, start=start, wide=True)
    ids = np.array([i for i, row in enumerate(rows) if row[1][0] == "dd"], int)
    prefix = int(np.count_nonzero(ids < start))
    begin = start
    if not start:
        begin = next((i for i, r in enumerate(rows) if r[1][0] != "dd"), len(rows))
    if begin == len(rows):
        return spinors.elements(rows, j, fit, jobs, start=start, wide=True)
    scale, lower = spinors.elements(rows, j, fit, jobs, start=begin, wide="mixed")
    if prefix < len(ids):
        _, dd = spinors.elements([rows[k] for k in ids], j, fit, jobs, start=prefix, wide=True)
        lower[np.ix_(ids[prefix:], ids)] = dd[prefix:]
    return scale, lower


def extend_open(j, level, size, base, widths, jobs, *, all_wide=False):
    fit, states, spec = level
    rows = primitives(j, states, size)
    extra = list(spinors.channel_rows(j, states, widths))
    scale, lower = hybrid(j, fit, rows + extra, jobs, start=len(rows), all_wide=all_wide)
    return add_open(j, states, spec, base, scale, lower[len(rows) :], widths)
