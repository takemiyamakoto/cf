"""Block assembly of the two-word microscopic matrices."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import (
    cluster_ladder,
    free_join,
    integral_basis,
    product_basis,
    spinor_study,
    spinors,
    tensor_basis,
)

COMPACT = 448
NINNER = 10


def widths():
    return np.r_[spinor_study.radial_widths(), 1 / np.square(free_join.EXTRA)]


def layout(j, largest=9, compact=COMPACT):
    """Unique primitive rows in integral block order, independent of cluster eigenvectors."""
    if j not in (0, 2) or not 3 <= largest <= 9 or compact < 0:
        raise ValueError("invalid primitive grid")
    w = widths()
    dd = {}
    for k in range(3, largest + 1):
        states = cluster_ladder.shapes(k)
        channels = list(spinors.channel_rows(j, states, w[:15]))
        for r in channels:
            if r[1][0] == "dd":
                dd[integral_basis.identity(r)] = r
    tri = [r for r in channels if r[1][0] == "three"]
    end = len(dd)
    rows = list(dd.values()) + tri
    steps = [(0, 3150), (3150, 4275), (4275, end)]
    steps = [(i, min(n, end)) for i, n in steps if i < end]
    steps.extend((end + i * len(tri) // 3, end + (i + 1) * len(tri) // 3) for i in range(3))
    m = len(rows)
    rows.extend(spinors.compact_rows(j, compact, 0))
    if compact:
        steps.append((m, len(rows)))
    extra = list(spinors.channel_rows(j, states, w[15:]))
    steps.append((len(rows), len(rows) + len(extra)))
    return rows + extra, steps


@dataclass
class Storage:
    scale: np.ndarray
    blocks: list
    index: dict

    def get(self, left, right, jobs):
        """Read only the requested part of the stored lower triangle."""
        a = np.empty((len(left), len(right), 4), float)
        u, v = (np.ascontiguousarray(x, np.int32) for x in (left, right))
        if jobs < 1 or any(
            q.ndim != 1 or not q.size or q.min() < 0 or q.max() >= len(self.scale) for q in (u, v)
        ):
            raise ValueError("invalid primitive selection")
        for first, block in self.blocks:
            stop = block.shape[1]
            if max(u.max(), v.max()) < first or max(u.min(), v.min()) >= stop:
                continue
            tensor_basis._parallel(
                jobs,
                product_basis._kernel().gather,
                len(left),
                len(right),
                first,
                stop,
                u,
                v,
                block,
                a,
            )
        return a


def load(rows, steps, files, scale):
    index = {integral_basis.identity(row): i for i, row in enumerate(rows)}
    blocks = []
    end = 0
    for (first, n), path in zip(steps, files, strict=True):
        data = np.load(path, mmap_mode="r")
        if first != end or data.shape != (n - first, n, 4) or data.dtype != float:
            raise ValueError("bad integral block")
        end = n
        blocks.append((first, data))
    if len(index) != end or len(rows) != end or scale.shape != (end,) or not np.all(scale > 0):
        raise ValueError("bad primitive layout")
    return Storage(scale, blocks, index)


def generate(j, fit, jobs, folder, largest=9, compact=COMPACT):
    folder = Path(folder)
    folder.mkdir(exist_ok=True, parents=True)
    rows, steps = layout(j, largest, compact)
    files = []
    for first, n in steps:
        print("four-body integrals", j, first, n, flush=True)
        mode = "paired" if rows[n - 1][1][0] == "dd" and n != len(rows) else "grouped"
        scale, v = spinors.elements(rows[:n], j, fit, jobs, start=first, wide=mode)
        files.append(folder / f"j{j}-{first}.npy")
        np.save(files[-1], v[first:])
        del v
    return load(rows, steps, files, scale)


def parts(j, states, compact, store):
    w = widths()
    channels = list(spinors.channel_rows(j, states, w))
    ids = np.array([store.index[integral_basis.identity(r)] for r in channels])
    p = [0]
    for ch in range(3 + j):
        s = states[0 if ch == 0 else 1 + (ch - 1) % 2]
        p.append(p[-1] + len(w) * (s.rank if ch else s.rank * (s.rank + 1) // 2))
    if p[-1] != len(ids):
        raise ValueError("unexpected cluster ranks")
    result = [ids[u:v] for u, v in zip(p[:-1], p[1:], strict=True)]
    if compact:
        result.append(
            np.array(
                [
                    store.index[integral_basis.identity(r)]
                    for r in spinors.compact_rows(j, compact, 0)
                ]
            )
        )
    return result


def assemble(j, level, low, store, jobs, k=NINNER, compact=COMPACT, *, cache=None):
    """Return open functions, then closed functions by width, then compact blocks."""
    _, states, spec = level
    group = parts(j, states, compact, store)
    w = len(widths())
    size = [w + k * (len(g) // w - 1) for g in group[: 3 + j]]
    m = (3 + j) * w
    dimensions = np.array([(n - w) // k for n in size])
    base = m + np.arange(k)[:, None] * sum(dimensions)
    order = [
        np.r_[i * w : (i + 1) * w, (base + dimensions[:i].sum() + np.arange(d)).ravel()]
        for i, d in enumerate(dimensions)
    ]
    n = sum(size) + compact * (2 + j)
    if compact:
        order.append(np.arange(sum(size), n))
    out = np.empty((n, n, 4))

    def apply(i, x):
        scales = store.scale[group[i]]
        if i >= 3 + j:
            return product_basis.rescale(x, scales, jobs)
        ch = 0 if i == 0 else 1 + (i - 1) % 2
        return product_basis.transform(
            x, scales, spec[ch], low[ch], k, j if ch else 0, ch == 0, jobs
        )

    for i, u in enumerate(group):
        for r, v in enumerate(group[: i + 1]):
            print("contract", j, i, r, len(u), len(v), flush=True)
            # Only reuse deuteron and compact blocks within the same integral store.
            key = None
            if cache is not None and {i, r} <= {0, j + 3}:
                if cache.get("source") is not store:
                    cache.clear()
                    cache["source"] = store
                key = (
                    i,
                    r,
                    j,
                    k,
                    u.tobytes(),
                    v.tobytes(),
                    spec[0].coeff.tobytes(),
                    low[0][1].tobytes(),
                )
            if key is not None and key in cache:
                t = cache[key]
            else:
                x = store.get(u, v, jobs)
                y = apply(i, x)
                del x
                t = apply(r, y.transpose(1, 0, 2))
                del y
                if key is not None:
                    cache[key] = t
            a, b = (np.ascontiguousarray(index, np.int32) for index in (order[r], order[i]))
            if t.shape != (len(a), len(b), 4):
                raise ValueError("inconsistent product block")
            tensor_basis._parallel(
                jobs, product_basis._kernel().place, len(a), len(b), n, int(i == r), a, b, t, out
            )
            del t
    return out, dimensions
