"""Microscopic projected central, S–D, and D–D matrix elements for J=0,2."""

import ctypes
import math
from functools import lru_cache
from itertools import permutations

import numpy as np

from . import pionless as nn
from . import tensor_basis as tb
from . import tensor_dd as dd

PERMS = list(permutations(range(4)))


@lru_cache(maxsize=1)
def _lib():
    dll = tb._library()
    f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    n = ctypes.c_int
    dll.integrate_parts.argtypes = [n] * 4 + [f] * 5 + [i] + [f] * 5 + [n] * 2
    dll.dwave_parts.argtypes = [n] * 4 + [f] * 7 + [i] + [f] * 5
    dll.insertion_channels.argtypes = [n] * 5 + [f] * 7 + [i] + [f] * 2 + [i, n]
    for func in (dll.integrate_parts, dll.dwave_parts, dll.insertion_channels):
        func.restype = None
    return dll


def _restrict(w, central=False):
    """Keep three active particles, with a fourth inert spectator for recoupling."""
    out = w.copy() * 4
    out[..., [i for i, p in enumerate(PERMS) if p[3] != 3], :] = 0.0
    for k, (_, j) in enumerate(tb.PAIRS):
        if j == 3:
            for off in (1, 7, 13) if central else (0,):
                out[..., off + k] = 0.0
    if central:
        out[..., 20:] = 0.0
    return out


def central(b, ell, jobs, *, spectator=None, central_cutoff=1.29624):
    """N, H without triplet or 3N potential, and derivatives in both couplings."""
    if ell not in (0, 2) or jobs < 1:
        raise ValueError("expected S or D waves and at least one worker")
    if spectator is not None and (
        spectator not in (0, 1)
        or np.any(b.a[:, 2, :] != [0, 0, 0.5])
        or np.any(b.a[:, :, 2] != [0, 0, 0.5])
        or (ell == 2 and np.any(b.axis[:, 2]))
    ):
        raise ValueError("expected an independent scalar spectator with width 0.5")
    st = tb.states(b.spin)
    if spectator is not None and b.spin == 2:
        # Fix the charge of the spectator and hence that of the active triple.
        st = [(st[0][0], tb.states(0)[2 * spectator + 1][1])]
    t, w = nn.state_weights(4, st)
    if spectator is not None:
        w = _restrict(w, True)
    params = np.array(nn.INTERACTION)
    params[3:5] = 0
    params[6] = central_cutoff**2 / 2
    n = len(b.a)
    results = tuple(np.empty((n, n)) for _ in range(4))
    if ell == 0:
        norm = (8 * np.linalg.det(b.a)) ** 0.75

        integrate = _lib().integrate_parts

        def run(index):
            integrate(
                4,
                n,
                24,
                len(st),
                params,
                tb.DIFF,
                b.a,
                trans,
                norm,
                b.labels,
                w,
                *results,
                index,
                jobs,
            )

        from concurrent.futures import ThreadPoolExecutor

        trans = b.transformed()
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            list(pool.map(run, range(jobs)))
    else:
        vec = np.ascontiguousarray(np.einsum("ni,pij->npj", b.axis, t))
        tb._parallel(
            jobs,
            _lib().dwave_parts,
            n,
            len(st),
            params,
            tb.DIFF,
            b.a,
            b.transformed(),
            b.axis,
            vec,
            dd._scale(b),
            b.labels,
            w,
            *results,
        )
    if spectator is not None:
        results[1][:] -= 0.75 * nn.KIN * results[0]
    return results


def sd_weights(spin, J):
    """Trace over total M in a frame along the pair, for D bra, S ket."""
    if J not in (0, 2) or spin not in (0, 1, 2) or (J == 0 and spin != 2):
        raise ValueError("unsupported angular momenta")
    left = dd._aligned(spin, J)
    ts = np.array([s for s, _ in tb.states(J)])
    td = np.array([t for _, t in tb.states(spin)])
    tr = np.array([t for _, t in tb.states(J)])
    idx = np.arange(16).reshape((2,) * 4)
    out = np.zeros((len(td), len(ts), 24, 6))
    for p, perm in enumerate(PERMS):
        order = idx.transpose(perm).ravel()
        sign = (-1) ** sum(perm[i] > perm[j] for i, j in tb.PAIRS)
        iso = tr[:, order]
        for k, (i, j) in enumerate(tb.PAIRS):
            ex = idx.swapaxes(i, j).ravel()
            pt = td @ (iso - iso[:, ex]).T / 2
            zz = 1 - 2 * (((idx.ravel() >> (3 - i)) ^ (idx.ravel() >> (3 - j))) & 1)
            ang = 0.0
            for m, bra in left.items():
                if J == 0:
                    ket = ts[:, order]
                else:
                    ket = np.array([[2 - v.bit_count() == m for v in range(16)]]) / math.sqrt(
                        math.comb(4, 2 - m)
                    )
                op = (3 * zz + 1) * ket - 2 * ket[:, ex]
                ang += (1 if m == 0 else 2) * (bra @ op.T)
            out[:, :, p, k] = sign * math.sqrt(75.0) / ((2 * J + 1) * 24) * pt * ang
    out[abs(out) < 1.0e-16] = 0.0
    return out


def sd(d, s, cutoffs, jobs, *, spectator=None):
    w = sd_weights(d.spin, s.spin)
    if spectator is not None:
        # Restrict the D isospin singlet to the charge component of the S ket.
        # The tensor does not act on the spectator. Normalize its component.
        proj = tb.states(0)[2 * spectator + 1][1] @ tb.INCOMING[0][1]
        w = _restrict(w) / proj
    ell = np.ascontiguousarray(cutoffs, dtype=float) ** 2 / 2
    if ell.ndim != 1 or not ell.size:
        raise ValueError("invalid cutoffs")
    out = np.zeros((len(d.a), len(s.a), len(ell)))
    tb._parallel(
        jobs,
        _lib().insertion_channels,
        *out.shape,
        ell,
        tb.DIFF,
        d.a,
        s.transformed(),
        d.axis,
        dd._scale(d),
        (8 * np.linalg.det(s.a)) ** 0.75,
        d.labels,
        w,
        out,
        s.labels,
        w.shape[1],
    )
    return np.moveaxis(out, -1, 0)


def three_dd(d, cutoffs, jobs):
    # The two components of the isospin singlet give identical active tensor
    # elements by charge symmetry. Coulomb is included separately in central().
    w = _restrict(dd.weights(2, 2, 0))
    t, _ = nn.permutations_and_weights(4)
    v = np.ascontiguousarray(np.einsum("ni,pij->npj", d.axis, t))
    scale = dd._scale(d)
    ell = np.ascontiguousarray(cutoffs, dtype=float) ** 2 / 2
    if ell.ndim != 1 or not ell.size:
        raise ValueError("invalid cutoffs")
    data = np.zeros((len(d.a), len(d.a), len(ell)))
    tb._parallel(
        jobs,
        dd._library().tensor_dd,
        *data.shape,
        1,
        1,
        ell,
        tb.DIFF,
        d.a,
        d.transformed(),
        d.axis,
        v,
        scale,
        scale,
        d.labels,
        d.labels,
        w,
        data,
    )
    return np.moveaxis(data, -1, 0)


def geometry(settings, clusters):
    from . import four_body as fb

    _, _, nr, compact, seed, largest = settings
    widths = 1 / np.geomspace(0.60, largest, nr) ** 2
    intrinsic = list(fb._intrinsic(*clusters))
    return widths, {s: tb.basis(intrinsic, widths, compact, seed, s) for s in (0, 1, 2)}


def primitives(settings, cutoffs, jobs=4, central_cutoff=1.29624):
    """Generate coefficient-independent operators. Cluster eigenvectors are contracted later."""
    nd, nt = settings[:2]
    _, b = geometry(settings, (nn.deuteron(nd), nn.trinucleon(nt), nn.trinucleon(nt, True)))
    central_blocks = {
        (ell, s): central(b[s], ell, jobs, central_cutoff=central_cutoff)
        for ell, s in ((0, 2), (2, 2), (2, 1), (2, 0), (0, 0))
    }
    sd_blocks = {(i, j): sd(b[i], b[j], cutoffs, jobs) for i, j in ((2, 2), (0, 2), (1, 2), (2, 0))}
    dd_blocks = {
        (i, j): dd.matrix(b[i], b[j], cutoffs, jobs) for i, j in ((2, 2), (1, 1), (2, 0), (2, 1))
    }
    return central_blocks, sd_blocks, dd_blocks


def hyperradial(b, ell, ranges, jobs):
    """Matrix of exp(−ρ²/R²) with ρ² the sum of squared Jacobi coordinates."""
    f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    func = _lib().hyperradial
    func.argtypes = [ctypes.c_int] * 6 + [f] * 6 + [i] + [f] * 2
    func.restype = None
    r = np.ascontiguousarray(ranges, dtype=float)
    if r.ndim != 1 or not len(r) or not np.isfinite(r).all() or (r <= 0).any() or ell not in (0, 2):
        raise ValueError("invalid four-body range or angular momentum")
    t, w = nn.state_weights(4, tb.states(b.spin))
    vec = np.ascontiguousarray(np.einsum("ni,pij->npj", b.axis, t))
    scale = dd._scale(b) if ell else (8 * np.linalg.det(b.a)) ** 0.75
    data = np.zeros((len(b.a), len(b.a), len(r)))
    tb._parallel(
        jobs,
        func,
        len(b.a),
        len(w),
        ell,
        len(r),
        2 / r**2,
        b.a,
        b.transformed(),
        b.axis,
        vec,
        scale,
        b.labels,
        np.ascontiguousarray(w[..., 0]),
        data,
    )
    return np.moveaxis(data, -1, 0)


def four_force(settings, ranges, jobs):
    nd, nt = settings[:2]
    _, b = geometry(settings, (nn.deuteron(nd), nn.trinucleon(nt), nn.trinucleon(nt, True)))
    return {
        (ell, s): hyperradial(b[s], ell, ranges, jobs)
        for ell, s in ((0, 2), (2, 2), (2, 1), (2, 0), (0, 0))
    }
