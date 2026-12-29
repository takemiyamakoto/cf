"""Consistent bound-cluster thresholds and normalized scalar projections."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.linalg import block_diag, eigh
from scipy.optimize import brentq

from . import coupled_basis as cb
from . import coupled_nn
from . import pionless as nn
from . import tensor_basis as tb

# Schiavilla et al., arXiv:2102.02327, Table X (rounded MeV).
TRITON = 8.48


@dataclass
class Triple:
    s: tb.Basis
    d: tb.Basis
    norm: np.ndarray
    h: np.ndarray
    force: np.ndarray
    x: np.ndarray
    xs: np.ndarray
    labels: np.ndarray


def triple(fit, count, charge, jobs=1):
    # Embedding the active triple and an inert spin-half in J=0 selects total
    # j=1/2 of the triple. L=0 has triple spin 1/2, L=2 has triple spin 3/2.
    a = [
        np.diag([1 / b**2, 1 / c**2, 0.5])
        for b in np.geomspace(0.47, 5.4, count)
        for c in np.geomspace(0.5, 5.9, count)
    ]
    labels = np.tile([0, 1], len(a)) + 2 * charge
    s = tb.Basis(np.repeat(a, 2, axis=0), labels, np.tile([1.0, 0, 0], (len(labels), 1)), None, 0)
    # Allow an internal D wave on either Jacobi coordinate and a mixed term.
    d = tb.Basis(
        np.repeat(a, 3, axis=0),
        np.zeros(3 * len(a), int),
        np.tile([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]], (len(a), 1)),
        None,
        2,
    )

    def diagonal(b, ell):
        n, h, t, v = cb.central(b, ell, jobs, spectator=charge, central_cutoff=fit.central_cutoff)
        return n, h + fit.central * t, v

    ns, hs, vs = diagonal(s, 0)
    nd, hd, vd = diagonal(d, 2)
    sd = fit.strength * cb.sd(d, s, [fit.cutoff], jobs, spectator=charge)[0]
    hd += fit.strength * cb.three_dd(d, [fit.cutoff], jobs)[0]
    h = np.block([[hs, sd.T], [sd, hd]])
    n = block_diag(ns, nd)
    xs = nn.orthogonalizer(ns, 1.0e-11)
    x = block_diag(xs, nn.orthogonalizer(nd, 1.0e-11))
    return Triple(s, d, n, h, block_diag(vs, vd), x, xs, labels)


def _bound(tr, force=None):
    h = tr.x.T @ tr.h @ tr.x
    f = tr.x.T @ tr.force @ tr.x
    if force is None:

        def error(c):
            return eigh(h + c * f, subset_by_index=(0, 0), eigvals_only=True)[0] + TRITON

        force = brentq(error, -100.0, 300.0, xtol=2.0e-10)
    vals, w = eigh(h + force * f, subset_by_index=(0, 0))
    vector = tr.x @ w[:, 0]
    split = len(tr.labels)
    u = vector[:split]
    hss = (tr.h + force * tr.force)[:split, :split]
    p = u @ tr.norm[:split, :split] @ u
    u = u / np.sqrt(p)
    s = nn.Cluster(tr.s.a[:, :2, :2], tr.labels, u, float(vals[0]))
    return s, float(u @ hss @ u), 1.0 - float(p), float(force)


@dataclass
class Clusters:
    fit: coupled_nn.CoupledCalibration
    force: float
    intrinsic: tuple
    projected: np.ndarray
    probabilities: np.ndarray

    @property
    def thresholds(self):
        d, t, h = self.intrinsic
        return np.array([2 * d.energy, t.energy, h.energy])


@lru_cache(maxsize=12)
def clusters(fit, nd, nt):
    d = coupled_nn.s_cluster(fit, nd)
    t, ts, pt, c3 = _bound(triple(fit, nt, 0))
    h, hs, ph, _ = _bound(triple(fit, nt, 1), c3)
    params = list(nn.INTERACTION)
    params[3] = fit.central
    params[6] = fit.central_cutoff**2 / 2
    _, hd = nn.matrices(d.widths, d.labels, params)
    ds = d.coeff @ hd @ d.coeff
    return Clusters(
        fit, c3, (d, t, h), np.array([2 * ds, ts, hs]), np.array([fit.d_probability, pt, ph])
    )
