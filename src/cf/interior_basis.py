"""Contract restricted four-body integrals before solving for the open surface response.

The primitive matrices must contain the Cartesian gradient weak form, with
both spatial cuts already applied and no exterior subtraction. The only
boundary adjustment here converts each direct channel to a reduced radial wave.
"""

from dataclasses import dataclass, field, replace
from functools import lru_cache
from math import isqrt

import mpmath
import numpy as np
from scipy.linalg import eigh, lapack

from . import cluster_ladder as cl
from . import coupled_nn, intrinsic, paired_match, paired_reduction, shifted, spinors
from . import four_body as fb

# Widths (fm) from minimizing the isolated variational deuteron energy with
# intrinsic._deuteron_matrices and a common S/D length grid. No fusion inputs.
_D = {2: (0.92574009, 2.29060543), 3: (0.77941877, 1.35667301, 3.23199860), **intrinsic.COMPACT_D}
# Carry the earlier nested long- and short-distance additions into the
# directly integrated model. All choices precede the crystal readout.
_D.update({7 + k: _D[7] + cl.EXTRA_D[:k] for k in range(1, 4)})
_T = intrinsic.COMPACT_T


@dataclass(frozen=True)
class Basis:
    j: int
    widths: np.ndarray
    compact: int
    fit: coupled_nn.CoupledCalibration
    states: tuple
    spectra: tuple
    low: tuple
    rows: list
    forms: tuple = field(repr=False)
    _subsets: dict = field(default_factory=dict, repr=False, compare=False)

    @property
    def release(self):
        return np.array([2 * self.states[0].energy - x.energy for x in self.states[1:]])

    @property
    def channels(self):
        return (0, 1, 2) + ((1, 2) if self.j else ())


@lru_cache(maxsize=12)
def _levels(nd, nt, jobs, d_lengths=None):
    fit = coupled_nn.calibrate()
    d = intrinsic.deuteron(fit, nd, widths=_D[nd] if d_lengths is None else d_lengths)
    low = []
    states = [d]
    forms = [cl._deuteron(fit, d.s.widths[:, 0, 0])]
    spec = [cl._solve(d, *forms[0], jobs, corrections=low)]
    for charge in (0, 1):
        s, t = intrinsic._trimer_basis(nt, charge, _T[nt])
        state = intrinsic.State(
            np.nan,
            intrinsic._component(s, charge, 0),
            intrinsic._component(t, charge, 2),
            np.nan,
            len(s.a) + len(t.a),
            np.nan,
        )
        states.append(state)
        forms.append(cl._trimer(fit, charge, s, t, jobs))
        spec.append(cl._solve(state, *forms[-1], jobs, corrections=low))
    _validate(states, spec)
    return fit, tuple(states), tuple(spec), tuple(low), tuple(forms)


def _validate(states, spec):
    d = states[0]
    if not (d.energy < 0 and all(x.energy < 2 * d.energy for x in states[1:])):
        raise ArithmeticError("basis does not bind all clusters below the required thresholds")
    if (
        min(spec[0].energies[1] - d.energy, *(x.energies[1] - 2 * d.energy for x in spec[1:]))
        <= shifted.LIMIT
    ):
        raise ArithmeticError("an internal excitation lies in the open-channel window")


def _integer(value):
    return isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_))


def make(j, widths, nd=4, nt=2, compact=0, jobs=1, *, d_lengths=None):
    """Build normalized S,D products. Widths are exponents in inverse fm²."""
    w = np.array(widths, float)
    if (
        not all(_integer(v) for v in (j, nd, nt, compact, jobs))
        or j not in (0, 2)
        or nd < 2
        or (d_lengths is None and nd not in _D)
        or nt not in _T
        or compact < 0
        or jobs < 1
    ):
        raise ValueError("invalid sector, intrinsic counts, compact count or jobs")
    if (
        w.ndim != 1
        or not w.size
        or not np.all(np.isfinite(w) & (w > 0))
        or len(np.unique(w)) != len(w)
    ):
        raise ValueError("expected distinct positive radial exponents")
    if d_lengths is not None:
        lengths = np.asarray(d_lengths, float)
        if (
            lengths.shape != (nd,)
            or not np.all(np.isfinite(lengths) & (lengths > 0))
            or len(set(lengths)) != nd
        ):
            raise ValueError("expected one distinct positive length per S,D pair")
        d_lengths = tuple(map(float, lengths))
    fit, states, spec, low, forms = _levels(nd, nt, jobs, d_lengths)
    rows = [
        *spinors.channel_rows(j, states, w),
        *spinors.compact_rows(j, compact, (j + 3) * len(w)),
    ]
    return Basis(j, w, compact, fit, states, spec, low, rows, forms)


def _transform(b, ch):
    """Intrinsic product eigenvectors in primitive order, ground state first."""
    m, dm = b.spectra[ch].coeff, b.low[ch][1]
    if ch:
        return 2 * m, 2 * dm
    i, j = np.triu_indices(len(m))
    r, s = i[:, None], j[:, None]
    # There is one unordered column (a,c), a<=c, for each pair of
    # deuteron eigenstates, including simultaneous double excitations.
    a, c = np.triu_indices(len(m))

    def term(x, y):
        return cl._product((m[r, x], dm[r, x]), (m[s, y], dm[s, y]))

    q = cl._sum(term(a, c), term(c, a))
    root3, root6 = (np.sqrt(3.0), 1.0035084221806903e-16), (np.sqrt(6.0), 2.168616518103246e-16)
    scale = tuple(
        np.where(a == c, v, u) * np.where(r == s, 0.5, 1.0)
        for v, u in zip(root3, root6, strict=True)
    )
    return cl._product(q, scale)


def _matrix(x, n):
    # Avoid stacking two large memory-mapped inputs solely for validation.
    if isinstance(x, (tuple, list)) and len(x) == 2:
        m = x
    else:
        if not np.isrealobj(x):
            raise ValueError("expected real primitive matrix")
        m = np.asarray(x, float)
        if m.shape == (n, n):
            m = (m, np.zeros_like(m))
    if len(m) != 2 or not all(
        np.isrealobj(a)
        and np.shape(a) == (n, n)
        and np.isfinite(a).all()
        and np.array_equal(np.transpose(a), a)
        for a in m
    ):
        raise ValueError("expected finite symmetric normalized primitive matrix")
    return tuple(np.asarray(a, float) for a in m)


def _blocks(rotations, count, closed):
    """Preserve logical indices while packing only requested excitations."""
    blocks = []
    start = 0
    for c in rotations:
        ids = np.full((count, len(c[0])), -1, dtype=int)
        keep = np.zeros_like(ids, dtype=bool)
        keep[:, 0] = True
        keep[closed] = True
        end = start + np.count_nonzero(keep)
        ids[keep] = np.arange(start, end)
        blocks.append(ids)
        start = end
    return tuple(blocks), start


def _rotate(m, rotations, blocks, compact_start, jobs, *, tile=256):
    """Cᵀ m C without constructing a dense block diagonal C.

    Form rectangular intermediates. All primitive components contribute
    to each retained column. Widths with no excited columns need only the
    ground product. The two passes preserve the inner summation order.
    """
    count = blocks[0].shape[0]
    full = np.flatnonzero(blocks[0][:, 1] >= 0)
    ground = np.flatnonzero(blocks[0][:, 1] < 0)
    size = compact_start + len(m[0]) - sum(x.size for x in blocks)

    def left(x):
        result = tuple(np.empty((size, v.shape[1])) for v in x)
        start = 0
        for c, block in zip(rotations, blocks, strict=True):
            d = len(c[0])
            end = start + count * d
            for ix, columns in ((full, d), (ground, 1)):
                if not len(ix):
                    continue

                # Limit the packed RHS and both words of the output to one
                # slab. Gathering all primitive columns here would duplicate
                # entire submatrices several times per simultaneous worker.
                dst = block[ix, :columns]
                lhs = tuple(y[:, :columns].T for y in c)
                for offset in range(0, x[0].shape[1], tile):
                    span = slice(offset, offset + tile)

                    def gather(v):
                        mat = v[start:end, span].reshape(count, d, -1)
                        if len(ix) != count:
                            mat = mat[ix]
                        return mat.transpose(1, 0, 2).reshape(d, -1)

                    rhs = tuple(gather(v) for v in x)
                    a = cl._matmul(lhs, rhs, min(columns, jobs))
                    for y, z in zip(a, result, strict=True):
                        z[dst, span] = y.reshape(columns, len(ix), -1).transpose(1, 0, 2)
                    del a, rhs
            start = end
        for v, z in zip(x, result, strict=True):
            z[compact_start:] = v[start:]
        return result

    x = left(tuple(v.T for v in left(m)))
    # Keep TwoSum temporaries bounded, without assuming that transposed
    # entries have identical low words before symmetrization.
    result = tuple(np.empty_like(v) for v in x)
    for offset in range(0, size, tile):
        span = slice(offset, offset + tile)
        pair = cl._sum(tuple(v[span] for v in x), tuple(v.T[span] for v in x))
        for target, value in zip(result, pair, strict=True):
            target[span] = value * 0.5
    return result


@dataclass(frozen=True)
class Contracted:
    basis: Basis
    radius: float
    norm: tuple
    ham: tuple
    edge: tuple
    # Each partition is indexed by [relative width, internal state].
    blocks: tuple
    compact_start: int


def _boundary(b, split, ham, blocks, closed):
    mp = mpmath.mp.clone()
    mp.dps = 50
    s = mp.mpf(float(split))
    m = len(ham[0])
    edge = tuple(np.zeros((m, len(b.channels))) for _ in range(2))
    for k, (ch, ids) in enumerate(zip(b.channels, blocks, strict=True)):
        ell = b.j if ch else 0
        p = ell + mp.mpf("1.5")
        w = [mp.mpf(float(x)) for x in b.widths]
        g = np.array(
            [mp.sqrt(2 * x**p / mp.gamma(p)) * s ** (ell + 1) * mp.exp(-x * s * s / 2) for x in w],
            dtype=object,
        )
        for v, a in zip(edge, paired_match._pair(g), strict=True):
            v[ids[:, 0], k] = a
        # ∫ r² (u/r)' (v/r)' dr = ∫ u' v' dr - u(s)v(s)/s.
        # Convert every direct Cartesian gradient into the reduced form,
        # including the eigenproducts subsequently eliminated as closed.
        term = paired_match._pair(np.outer(g, g) * (mp.mpf(float(fb.KAPPA[ch])) / s))
        for selected, columns in ((np.arange(len(ids)), slice(0, 1)), (closed, slice(1, None))):
            if not len(selected):
                continue
            group = ids[selected, columns]
            ix = (group[:, None, :], group[None, :, :])
            delta = tuple(v[np.ix_(selected, selected)][:, :, None] for v in term)
            ham[0][ix], ham[1][ix] = cl._sum(tuple(z[ix] for z in ham), delta)
    return edge


def contract(b, norm, ham, split, *, jobs=1, closed_ids=None):
    """Rotate the complete restricted matrices, once per radius and sector.

    Both inputs must be symmetric, normalized in the primitive basis, with
    shape (n,n) or (2,n,n) for high and low words. H is absolute, in MeV.
    closed_ids optionally selects the radial widths at which to construct
    the complete set of excited products. Every ground product is retained.
    """
    if not np.isfinite(split) or split <= 0 or not _integer(jobs) or jobs < 1:
        raise ValueError("positive matching radius and worker count required")
    transforms = [_transform(b, ch) for ch in range(3)]
    rotations = [transforms[ch] for ch in b.channels]
    closed = _indices(closed_ids, len(b.widths), True)
    blocks, first = _blocks(rotations, len(b.widths), closed)
    n, h = (_rotate(_matrix(v, len(b.rows)), rotations, blocks, first, jobs) for v in (norm, ham))
    edge = _boundary(b, split, h, blocks, closed)
    return Contracted(b, float(split), n, h, edge, blocks, first)


def _indices(v, limit, allow_empty):
    if v is None:
        v = limit
    if _integer(v):
        if not 0 <= v <= limit:
            raise ValueError("invalid width count")
        v = np.arange(v)
    ids = np.asarray(v)
    if (
        ids.ndim != 1
        or (not len(ids) and not allow_empty)
        or (len(ids) and ids.dtype.kind not in "iu")
        or len(set(ids)) != len(ids)
        or np.any(ids < 0)
        or np.any(ids >= limit)
    ):
        raise ValueError("expected distinct valid radial indices")
    return ids.astype(int)


def _select(a, opened, closed, compact):
    b = a.basis
    if compact is None:
        compact = b.compact
    if not _integer(compact) or not 0 <= compact <= b.compact:
        raise ValueError("invalid compact count")
    op = _indices(opened, len(b.widths), False)
    ex = _indices(closed, len(b.widths), True)
    if np.any(a.blocks[0][ex, 1] < 0):
        raise ValueError("closed radial width omitted during contraction")
    ids = np.concatenate(
        [blk[op, 0] for blk in a.blocks]
        + [blk[ex, 1:].ravel() for blk in a.blocks]
        + [a.compact_start + np.arange(compact * (2 + b.j))]
    )
    ix = np.ix_(ids, ids)
    n, h = (tuple(x[ix] for x in m) for m in (a.norm, a.ham))
    edge = tuple(x[ids] for x in a.edge)
    return n, h, edge


def _pencil(b, n, h, energy):
    e = paired_reduction._energy(b.states[0], b.low[0], energy)
    return paired_reduction._minus(h, cl._product(n, e))


def _check(n, positive):
    """Cholesky pivots, with two-word recheck near a singular direction."""
    diag = {}
    for key, q in (("norm", n), ("energy", positive)):
        tri, info = lapack.dpotrf(q[0], lower=True, clean=False)
        if not info:
            rc, status = lapack.dpocon(tri, np.linalg.norm(q[0], 1), uplo="L")
        # The dense two-word factorization is cubic. Reserve it for
        # failed high-word Cholesky tests and numerically marginal forms.
        if info or status or not rc > 1e-15:
            return paired_match.check(np.stack([np.stack(v, -1) for v in (n, positive)]))
        diag[key + "_failure"] = 0
        diag[key + "_pivot"] = float(np.min(tri.diagonal() ** 2 / q[0].diagonal()))
    return diag


def _inverse(a, jobs, diag):
    solve = paired_reduction.factor(a[0], False)

    def apply(rhs):
        high = solve(rhs[0])
        x = high, np.zeros_like(high)
        scale = np.linalg.norm(rhs[0])
        if not np.isfinite(scale) or not scale:
            raise ArithmeticError("invalid inverse source")
        for i in range(6):
            r = paired_reduction._minus(rhs, cl._matmul(a, x, jobs))
            residual = np.linalg.norm(r[0]) / scale
            dx = solve(r[0])
            correction = np.linalg.norm(dx) / np.linalg.norm(x[0])
            if not np.isfinite(correction) or correction > 0.5:
                raise ArithmeticError("unstable inverse")
            x = cl._sum(x, (dx, 0.0))
            if i and correction < 2e-10 and residual < 1e-8:
                diag["max_relative_correction"] = max(
                    diag["max_relative_correction"], float(correction)
                )
                diag["max_relative_residual"] = max(diag["max_relative_residual"], float(residual))
                return x
        raise ArithmeticError("inverse refinement did not settle")

    return apply


def _green(b, n, h, edge, jobs, diag, check_endpoints):
    def at(energy):
        return _inverse(_pencil(b, n, h, energy), jobs, diag)

    def dot(x, y):
        z = cl._matmul(tuple(v.T for v in x), y, jobs)
        return paired_reduction._sym(z)[0]

    # G(z)=Bᵀ(A-zD)⁻¹B with D=STEP*N. Solve in the complete selected
    # space. Excited and compact functions have zero surface sources.
    solve = at(shifted.ENERGY)
    x = solve(edge)
    terms = [dot(edge, x)]
    step = cl._product(n, (shifted.STEP, 0.0))
    for k in range(4):
        y = cl._matmul(step, x, jobs)
        terms.append(dot(x, y))
        if k != 3:
            x = solve(y)
            terms.append(dot(y, x))
    if check_endpoints:
        errors = []
        for energy in (0.0, shifted.LIMIT):
            exact = dot(edge, at(energy)(edge))
            z = (energy - shifted.ENERGY) / shifted.STEP
            approx = np.polynomial.polynomial.polyval(z, np.array(terms))
            errors.append(np.linalg.norm(approx - exact) / np.linalg.norm(exact))
        diag["endpoint_relative"] = float(max(errors))
        if not diag["endpoint_relative"] < 1e-7:
            raise ArithmeticError("failed independent endpoint solve")
    return np.array(terms)


def _orthogonalize_open(norm, ham, edge, count, jobs):
    """Change coordinates in each open partition without truncating any modes.

    Work on the private copies returned by _select. Form the triangular
    inverse using both words of the actual restricted Gram block, instead of
    rounded radial overlaps. Transform every coupling and the boundary data.
    """
    mp = mpmath.mp.clone()
    mp.dps = 50
    worst = 0.0
    defect = 0.0
    min_pivot = np.inf
    for ch in range(edge[0].shape[1]):
        ix = slice(ch * count, (ch + 1) * count)
        a, b = (v[ix, ix] for v in norm)
        gram = mp.matrix(
            [
                [mp.mpf(float(u)) + mp.mpf(float(v)) for u, v in zip(x, y, strict=True)]
                for x, y in zip(a, b, strict=True)
            ]
        )
        try:
            lower = mp.cholesky(gram)
        except ValueError as exc:
            raise ArithmeticError("nonpositive open overlap") from exc
        min_pivot = min(min_pivot, min(float(lower[i, i] ** 2 / gram[i, i]) for i in range(count)))
        inv = lower**-1
        worst = max(worst, float(mp.mnorm(gram, mp.inf) * mp.mnorm(inv.T * inv, mp.inf)))
        left = paired_match._pair(np.array(inv.tolist(), dtype=object))
        right = tuple(u.T for u in left)
        for matrix in (norm, ham):
            rows = cl._matmul(left, tuple(u[ix] for u in matrix), jobs)
            block = paired_reduction._sym(cl._matmul(tuple(u[:, ix] for u in rows), right, jobs))
            for target, row, center in zip(matrix, rows, block, strict=True):
                row[:, ix] = center
                target[ix] = row
                target[:, ix] = row.T
        rhs = cl._matmul(left, tuple(u[ix] for u in edge), jobs)
        for w, v in zip(edge, rhs, strict=True):
            w[ix] = v
        defect = max(defect, float(np.max(np.abs((a - np.eye(count)) + b))))
    if not (np.isfinite(worst) and defect < 1e-10):
        raise ArithmeticError("open overlap transformation lost accuracy")
    return dict(open_condition_inf=worst, open_pivot=min_pivot, open_identity_error=defect)


def response(
    a, *, opened=None, closed=1, compact=None, jobs=1, check_endpoints=True, orthogonal_open=False
):
    """Solve a subset of the restricted basis. No extra radial cutoff is applied.

    An integer selects leading radial indices. Lists can independently choose
    the open and closed widths. All internal excitations enter each closed
    width, while compact counts are per angular block. Return (None, diag)
    for a rejected pencil or unreliable flux expansion.
    """
    if not _integer(jobs) or jobs < 1:
        raise ValueError("expected positive job count")
    b = a.basis
    n, h, edge = _select(a, opened, closed, compact)
    coord = {}
    if orthogonal_open:
        count = len(_indices(opened, len(b.widths), False))
        try:
            coord = _orthogonalize_open(n, h, edge, count, jobs)
        except ArithmeticError as error:
            return None, dict(dimension=len(n[0]), accepted=False, status=str(error))
    diag = dict(
        **coord,
        dimension=len(n[0]),
        **_check(n, _pencil(b, n, h, -35.0)),
        max_relative_correction=0.0,
        max_relative_residual=0.0,
        current_residual=None,
        moment_flux_change=None,
        endpoint_relative=None,
        accepted=False,
        status="nonpositive form",
    )
    if diag["norm_failure"] or diag["energy_failure"]:
        return None, diag
    try:
        terms = _green(b, n, h, edge, jobs, diag, check_endpoints)
        if not np.isfinite(terms).all():
            raise ArithmeticError("nonfinite inverse moments")
        r = shifted.Response(b.j, a.radius, b.release, terms)
        short = replace(r, coefficients=terms[:-2])
        grid = np.linspace(0, shifted.LIMIT, 41)
        slope, flux, _ = r.react(grid)
        if not np.all(flux > 0):
            raise ArithmeticError("nonpositive current")
        diag["current_residual"] = float(np.max(abs(slope.imag + flux.sum(axis=-1))))
        diag["moment_flux_change"] = float(np.max(abs(short.react(grid)[1] / flux - 1)))
        if not diag["moment_flux_change"] < 1e-7:
            raise ArithmeticError("unreliable current expansion")
    except (ArithmeticError, np.linalg.LinAlgError) as error:
        diag["status"] = str(error)
        return None, diag
    diag.update(accepted=True, status="accepted")
    return r, diag


def solve(
    b, norm, ham, split, *, opened=None, closed=1, compact=None, jobs=1, check_endpoints=True
):
    """Convenience wrapper for one restricted nuclear solution."""
    a = contract(b, norm, ham, split, jobs=jobs, closed_ids=closed)
    return response(
        a, opened=opened, closed=closed, compact=compact, jobs=jobs, check_endpoints=check_endpoints
    )


def _nested(forms, count, keep, dd, single=False):
    """Greedy variational deletion using only the isolated cluster matrices."""

    def indices(x, y):
        if dd:
            return x
        pairs = x if single else (x[:, None] * count + y).ravel()
        return (2 * pairs[:, None] + [0, 1]).ravel()

    def score(option):
        ids = indices(*option)
        ids = np.r_[ids, ids + len(forms[0][0][0]) // 2]
        ix = np.ix_(ids, ids)
        return sum(
            eigh(h[0][ix], n[0][ix], subset_by_index=(0, 0), eigvals_only=True)[0] for n, h in forms
        )

    x = y = np.arange(count)
    while len(x) > keep:
        # One length for the deuteron. For a trimer remove a row and
        # column from the intrinsic grid, preserving a Cartesian product.
        xx = [np.delete(x, i) for i in range(len(x))]
        yy = [y] if dd or single else [np.delete(y, i) for i in range(len(y))]
        x, y = min(((a, b) for a in xx for b in yy), key=score)
    return indices(x, y)


def _subspace(b, nd, nt, jobs, pairs=None):
    d = len(b.states[0].s.labels)
    total = len(b.states[1].s.labels) // 2
    if nd is None:
        nd = d
    if not _integer(nd) or not _integer(jobs) or jobs < 1 or not 2 <= nd <= d:
        raise ValueError("invalid nested cluster sizes or worker count")
    if nt is not None:
        t = isqrt(total)
        if pairs is not None or not _integer(nt) or not 2 <= nt <= t or t * t != total:
            raise ValueError("nt requires a square trimer grid and no explicit pair count")
        mode = (t, nt, False)
    else:
        if pairs is None:
            pairs = total
        if not _integer(pairs) or not 2 <= pairs <= total:
            raise ValueError("invalid nested trimer pair count")
        mode = (total, pairs, True)
    if nd == d and mode[0] == mode[1]:
        return b, np.arange(len(b.rows))
    key = (nd, nt, pairs)
    if key in b._subsets:
        return b._subsets[key]
    deuteron = _nested(b.forms[:1], d, nd, True)
    trimer = _nested(b.forms[1:], mode[0], mode[1], False, mode[2])
    states, spec, low, forms, internal = [], [], [], [], []
    for old, pair, ids in zip(b.states, b.forms, (deuteron, trimer, trimer), strict=True):

        def part(v):
            return intrinsic.Component(
                v.widths[ids], v.labels[ids], v.axis[ids], np.empty(len(ids))
            )

        state = intrinsic.State(np.nan, part(old.s), part(old.d), np.nan, 2 * len(ids), np.nan)
        both = np.r_[ids, len(old.s.coeff) + ids]
        internal.append(both)
        ix = np.ix_(both, both)
        matrices = tuple(tuple(x[ix] for x in a) for a in pair)
        forms.append(matrices)
        spec.append(cl._solve(state, *matrices, jobs, corrections=low))
        states.append(state)
    _validate(states, spec)
    # D-D uses unordered primitive pairs. Its row indices correspond to the
    # packed upper triangle in combinations_with_replacement order.
    i, j = np.triu_indices(len(internal[0]))
    i, j = internal[0][i], internal[0][j]
    internal[0] = i * (4 * d - i + 1) // 2 + j - i
    w = len(b.widths)
    blocks = []
    start = 0
    for ch in b.channels:
        size = b.states[ch].rank if ch else d * (2 * d + 1)
        blocks.append((start + size * np.arange(w)[:, None] + internal[ch]).ravel())
        start += w * size
    take = np.concatenate([*blocks, np.arange(start, len(b.rows))])
    rows = [*spinors.channel_rows(b.j, states, b.widths), *b.rows[start:]]
    small = Basis(
        b.j, b.widths, b.compact, b.fit, tuple(states), tuple(spec), tuple(low), rows, tuple(forms)
    )
    b._subsets[key] = small, take
    return small, take


def subset(b, norm, ham, *, nd=None, nt=None, pairs=None, jobs=1):
    """Select nested deuteron and trimer grids from *uncontracted* integrals.

    Each deletion minimizes the isolated deuteron energy or the sum of the
    two isolated three-body energies on the reduced grid. Each trimer
    length set is shared by both charge states. Recompute all eigenstates
    and ground-state coefficients before contracting the sliced matrices.
    Set nt for a smaller square grid. Alternatively pairs drops individual
    (x,y) length pairs, keeping both S and both D primitives at each pair.
    """
    small, ids = _subspace(b, nd, nt, jobs, pairs=pairs)
    ix = np.ix_(ids, ids)

    def select(m):
        return tuple(x[ix] for x in _matrix(m, len(b.rows)))

    return small, select(norm), select(ham)
