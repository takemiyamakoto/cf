"""Simultaneous S,D bound-cluster states in the regulated Gaussian interaction."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import block_diag, eigh
from scipy.special import gamma

from . import coupled_basis as cb
from . import coupled_nn
from . import pionless as nn
from . import tensor_basis as tb

# The strength already fixed in results/coupled/scattering/convergence.csv (primary).
THREE_BODY = -18.684198418375367
TOL = 1.0e-11

# Compact variational scales in fm. See docs/intrinsic.md for the basis search.
COMPACT_D = {
    4: (0.70644919, 1.08083161, 2.06196269, 4.23476768),
    5: (0.67581991, 0.97765932, 1.61979777, 2.84409163, 5.24143056),
    6: (0.66896259, 0.94905057, 1.47294137, 2.35613111, 3.83139482, 6.38996105),
    7: (0.66790757, 0.94444035, 1.44122758, 2.21226851, 3.29910308, 4.88179164, 7.44189299),
}

COMPACT_T = {
    count: (np.geomspace(0.47, 5.4, 17)[x], np.geomspace(0.5, 5.9, 17)[y])
    for count, x, y in [
        (2, [3, 7], [6, 11]),
        (3, [3, 6, 11], [4, 7, 11]),
        (4, [2, 4, 6, 10], [2, 4, 8, 12]),
        (5, [2, 4, 6, 9, 12], [2, 5, 8, 11, 14]),
    ]
}


@dataclass
class Component:
    widths: np.ndarray
    labels: np.ndarray
    axis: np.ndarray
    coeff: np.ndarray


@dataclass
class State:
    energy: float
    s: Component
    d: Component
    d_probability: float
    rank: int
    residual: float

    @property
    def vector(self):
        return np.concatenate((self.s.coeff, self.d.coeff))


def _solve(s, d, norm, h, tol):
    if not 0 < tol < 1 or not np.isfinite(h).all():
        raise ValueError("invalid norm cutoff or nonfinite Hamiltonian")
    split = len(s.labels)
    xs = nn.orthogonalizer(norm[:split, :split], tol)
    xd = nn.orthogonalizer(norm[split:, split:], tol)
    x = block_diag(xs, xd)
    mat = x.T @ h @ x
    vals, vecs = eigh((mat + mat.T) / 2, subset_by_index=(0, 0))
    en, vec = float(vals[0]), vecs[:, 0]
    c = x @ vec
    c /= np.sqrt(c @ norm @ c)
    # The sign of a component with a large overlap fixes the global phase.
    probe = (norm @ c)[:split]
    if probe[np.argmax(abs(probe))] < 0:
        c = -c
    s.coeff, d.coeff = c[:split], c[split:]
    pd = d.coeff @ norm[split:, split:] @ d.coeff
    residual = np.linalg.norm(x.T @ (h @ c - en * (norm @ c)))
    return State(en, s, d, float(pd), x.shape[1], float(residual))


def _grid(count, widths, limits):
    if not isinstance(count, (int, np.integer)) or count < 1:
        raise ValueError("expected a positive width count")
    b = np.geomspace(*limits, count) if widths is None else np.asarray(widths, float)
    if b.shape != (count,) or not np.isfinite(b).all() or np.any(b <= 0):
        raise ValueError("expected a vector of positive finite widths in fm")
    return b


def _moment(power, decay):
    a = (power + 1) / 2
    return gamma(a) / (2 * decay**a)


def _deuteron_matrices(fit, b):
    a = 1 / b**2
    decay = (a[:, None] + a) / 4
    p = {ell: _moment(2 * ell + 2, a / 2) ** -0.5 for ell in (0, 2)}

    def element(ell, m, cutoff=0.0, power=0):
        return np.outer(p[ell], p[m]) * _moment(ell + m + 2 + power, decay + cutoff**2 / 4)

    def diagonal(ell):
        n = element(ell, ell)
        t = coupled_nn.KINETIC * (ell + 1.5) * np.outer(a, a) / (4 * decay) * n
        return n, t + fit.central * element(ell, ell, fit.central_cutoff)

    ns, hs = diagonal(0)
    nd, hd = diagonal(2)
    sd = np.sqrt(8) * fit.strength * element(0, 2, fit.cutoff, 2)
    hd -= 2 * fit.strength * element(2, 2, fit.cutoff, 2)
    return block_diag(ns, nd), np.block([[hs, sd], [sd.T, hd]])


def deuteron(fit, count, *, widths=None, tol=TOL):
    """Use physical r=√2 x and normalized reduced radial waves r^(ell+1) exp(−r²/4b²)."""
    b = _grid(count, widths, (0.36, 12.0))
    n, h = _deuteron_matrices(fit, b)

    def block():
        return Component(
            (1 / b**2)[:, None, None],
            np.zeros(count, np.int32),
            np.ones((count, 1)),
            np.empty(count),
        )

    return _solve(block(), block(), n, h, tol)


def radial(state, r):
    """Deuteron reduced S,D waves as functions of physical pair separation in fm."""
    r = np.asarray(r, float)
    if np.any(r < 0) or not np.isfinite(r).all() or state.s.widths.shape[1] != 1:
        raise ValueError("expected a deuteron and nonnegative finite radii")

    def wave(v, ell):
        a = v.widths[:, 0, 0]
        f = v.coeff / np.sqrt(_moment(2 * ell + 2, a / 2))
        return r ** (ell + 1) * (np.exp(-np.multiply.outer(r**2, a) / 4) @ f)

    return wave(state.s, 0), wave(state.d, 2)


def _trimer_basis(count, charge, widths, correlations=()):
    if charge not in (0, 1):
        raise ValueError("expected 0 for a triton or 1 for a helion")
    b, c = (None, None) if widths is None else widths
    a = [
        np.diag([x**-2, y**-2, 0.5])
        for x in _grid(count, b, (0.47, 5.4))
        for y in _grid(count, c, (0.5, 5.9))
    ]
    # Off-diagonal spatial precision matrices are a separate correlation test.
    for x, y, z in correlations:
        if not (x > 0 and y > 0 and abs(z) < 1 and np.isfinite([x, y, z]).all()):
            raise ValueError("expected positive finite scales and absolute correlation below one")
        a.append(np.array([[x**-2, z / (x * y), 0.0], [z / (x * y), y**-2, 0.0], [0.0, 0.0, 0.5]]))
    labels = np.tile([0, 1], len(a)) + 2 * charge
    s = tb.Basis(np.repeat(a, 2, axis=0), labels, np.tile([1.0, 0, 0], (len(labels), 1)), None, 0)
    # With diagonal widths, x1*x2 is killed by antisymmetry of particles 1,2.
    axes = np.tile([[1.0, 0, 0], [0.0, 1, 0]], (len(a), 1))
    da = np.repeat(a, 2, axis=0)
    if len(correlations):
        da = np.concatenate([da, a[-len(correlations) :]])
        axes = np.vstack([axes, np.tile([1.0, 1.0, 0.0], (len(correlations), 1))])
    d = tb.Basis(da, np.zeros(len(da), int), axes, None, 2)
    return s, d


def _trimer_matrices(fit, charge, force, jobs, s, d):
    def diagonal(b, ell):
        n, h, t, v = cb.central(b, ell, jobs, spectator=charge, central_cutoff=fit.central_cutoff)
        return n, h + fit.central * t + force * v

    ns, hs = diagonal(s, 0)
    nd, hd = diagonal(d, 2)
    sd = fit.strength * cb.sd(d, s, [fit.cutoff], jobs, spectator=charge)[0]
    hd += fit.strength * cb.three_dd(d, [fit.cutoff], jobs)[0]
    return block_diag(ns, nd), np.block([[hs, sd.T], [sd, hd]])


def _component(b, charge, ell):
    labels = np.full(len(b.a), 2 * charge + 1, np.int32) if ell else b.labels
    return Component(b.a[:, :2, :2].copy(), labels, b.axis[:, :2].copy(), np.empty(len(labels)))


def trimer(fit, count, charge, force=THREE_BODY, jobs=1, *, widths=None, tol=TOL, correlations=()):
    """Solve a triton (charge=0) or helion (charge=1), retaining both angular components."""
    s, d = _trimer_basis(count, charge, widths, correlations)
    n, h = _trimer_matrices(fit, charge, force, jobs, s, d)
    return _solve(_component(s, charge, 0), _component(d, charge, 2), n, h, tol)


def save(path, state):
    """Store the two components in the original normalized Gaussian basis."""
    arrays = {
        f"{wave}_{field}": value
        for wave in ("s", "d")
        for field, value in vars(getattr(state, wave)).items()
    }
    np.savez_compressed(
        path,
        energy=state.energy,
        d_probability=state.d_probability,
        rank=state.rank,
        residual=state.residual,
        **arrays,
    )


def load(path):
    with np.load(path, allow_pickle=False) as f:

        def component(wave):
            return Component(**{key: f[f"{wave}_{key}"] for key in Component.__annotations__})

        return State(
            float(f["energy"]),
            component("s"),
            component("d"),
            float(f["d_probability"]),
            int(f["rank"]),
            float(f["residual"]),
        )


def _correlations(n):
    from scipy.stats import qmc

    u = qmc.Sobol(3, scramble=True, seed=62).random_base2(int(np.log2(n)))
    return np.column_stack(
        (0.36 * (7 / 0.36) ** u[:, 0], 0.36 * (7 / 0.36) ** u[:, 1], 0.05 + 0.8 * u[:, 2])
    )


def _trimer_scan(fit, charge, jobs):
    """Submatrices of a common metric let us compare successive *vectors*."""
    count, extra = 17, 128
    s, d = _trimer_basis(count, charge, None, _correlations(extra))
    n, h = _trimer_matrices(fit, charge, THREE_BODY, jobs, s, d)
    ns = len(s.labels)
    previous = None
    for size, added in [(3, 0), (5, 0), (9, 0), (17, 0), (17, 16), (17, 32), (17, 64), (17, 128)]:
        ix = np.arange(0, count, (count - 1) // (size - 1))
        pairs = (ix[:, None] * count + ix).ravel()
        pairs = np.r_[pairs, count**2 + np.arange(added)]
        si = (2 * pairs[:, None] + [0, 1]).ravel()
        di = np.r_[si, ns + np.arange(added)]
        flat = np.r_[si, ns + di]
        subset = np.ix_(flat, flat)

        def sub(b, ell, indices):
            block = _component(b, charge, ell)
            return Component(**{key: v[indices] for key, v in vars(block).items()})

        state = _solve(sub(s, 0, si), sub(d, 2, di), n[subset], h[subset], TOL)
        full = np.zeros(len(n))
        full[flat] = state.vector
        distance = None
        if previous is not None:
            delta = full - np.sign(full @ n @ previous) * previous
            distance = float(np.sqrt(max(0.0, delta @ n @ delta)))
        previous = full
        yield state, size, added, distance


def generate(out, jobs=1):
    from pathlib import Path

    from scipy.integrate import simpson
    from threadpoolctl import threadpool_limits

    from . import study

    if jobs < 1:
        raise ValueError("expected a positive worker count")
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    rows = []

    def record(name, state, count, added, delta, previous, ode=None):
        suffix = f"_{added}" if added else ""
        path = out / f"{name}_{count}{suffix}.npz"
        save(path, state)
        row = dict(
            state=name,
            file=path.name,
            widths=count,
            correlated=added,
            n_s=len(state.s.coeff),
            n_d=len(state.d.coeff),
            rank=state.rank,
            energy_mev=state.energy,
            d_probability=state.d_probability,
            change_mev=None if previous is None else state.energy - previous.energy,
            distance=delta,
            ode_distance=ode,
            residual_mev=state.residual,
            force_mev=None if name == "d" else THREE_BODY,
        )
        if not np.isfinite(state.energy) or not (0 < state.d_probability < 1):
            raise ArithmeticError("invalid state")
        print(
            name, count, added, state.energy, state.d_probability, delta, state.residual, flush=True
        )
        rows.append(row)

    with threadpool_limits(limits=1):
        fit = coupled_nn.calibrate()
        r = np.linspace(0, 120, 12001)
        reference = np.array(coupled_nn.waves(fit, r))
        previous = None
        prev_waves = None

        def norm(x):
            return float(np.sqrt(simpson((x**2).sum(axis=0), x=r)))

        for count in (5, 9, 17, 33, 65):
            state = deuteron(fit, count, widths=np.geomspace(0.28, 18, count))
            waves = np.array(radial(state, r))
            record(
                "d",
                state,
                count,
                0,
                None if previous is None else norm(waves - prev_waves),
                previous,
                norm(waves - reference),
            )
            previous, prev_waves = state, waves
        for charge, name in enumerate(("t", "h")):
            previous = None
            for state, count, added, delta in _trimer_scan(fit, charge, jobs):
                record(name, state, count, added, delta, previous)
                previous = state
    study.save_csv(out / "convergence.csv", rows)
    return rows


def compact(out, jobs=1):
    """Write the smaller product-channel spinors used for explicit embedding."""
    from pathlib import Path

    from threadpoolctl import threadpool_limits

    from . import study

    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    rows = []
    with threadpool_limits(limits=1):
        fit = coupled_nn.calibrate()
        for name, grid in [("d", COMPACT_D), ("t", COMPACT_T), ("h", COMPACT_T)]:
            for count, widths in grid.items():
                if name == "d":
                    state = deuteron(fit, count, widths=widths)
                else:
                    state = trimer(fit, count, int(name == "h"), jobs=jobs, widths=widths)
                path = out / f"compact_{name}_{count}.npz"
                save(path, state)
                rows.append(
                    dict(
                        state=name,
                        file=path.name,
                        widths=count,
                        n_s=len(state.s.coeff),
                        n_d=len(state.d.coeff),
                        rank=state.rank,
                        energy_mev=state.energy,
                        d_probability=state.d_probability,
                        residual_mev=state.residual,
                        force_mev=None if name == "d" else THREE_BODY,
                    )
                )
    study.save_csv(out / "compact.csv", rows)
    return rows


def main(argv=None):
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    compact(args.out, args.jobs)
    generate(args.out, args.jobs)


if __name__ == "__main__":
    main()
