"""Microscopic first-order tensor transfer from ⁵S₂ to ¹D₂ and ³D₂."""

import argparse
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import block_diag, eigh
from threadpoolctl import threadpool_limits

from . import four_body as fb
from . import study, tensor_basis, tensor_nn
from . import tensor_radial as radial

# The common nuclear Hamiltonian is sampled on this small energy interval.
GRID = np.linspace(0.0, 100.0e-6, 11)
BRANCHES = ("d1_p", "d1_n", "d3_p", "d3_n")


@dataclass
class Interior:
    poles: np.ndarray
    edge: np.ndarray
    transform: np.ndarray
    min_norm: float
    rank: int


def interior(space, spin, *, radius=40.0, num=72, width=7.0, rcond=1.0e-7, tol=1.0e-11):
    """Project the short-range part of each spin block, retaining the pole basis."""
    channels = tensor_basis.CHANNELS[spin]
    ell = 0 if spin == 2 else 2
    n, h = space.blocks[spin]
    h = h - space.thresholds[0] * n
    n = n.copy()
    offsets = space.thresholds - space.thresholds[0]
    size = len(space.widths)
    direct = radial.direct(space.widths, channels[0], ell)
    norm, kin, coul, edge, x, rank = radial.project(
        radius, space.widths, channels[0], ell, num, width, rcond
    )
    for i, c in enumerate(channels):
        p = slice(i * size, (i + 1) * size)
        n[p, p] -= direct[0]
        h[p, p] -= fb.KAPPA[c] * direct[1] + fb.CHARGE[c] * direct[2] + offsets[c] * direct[0]
    xx = block_diag(*([x] * len(channels)), np.eye(len(n) - len(channels) * size))
    n = xx.T @ n @ xx
    h = xx.T @ h @ xx
    u = np.zeros((len(n), len(channels)))
    for i, c in enumerate(channels):
        p = slice(i * num, (i + 1) * num)
        n[p, p] += norm
        h[p, p] += fb.KAPPA[c] * kin + fb.CHARGE[c] * coul + offsets[c] * norm
        u[p, i] = edge
    vals, v = eigh((n + n.T) / 2)
    if vals[0] < -1.0e-9 * vals[-1] or not 0 < tol < 1:
        raise ArithmeticError(f"invalid projected norm for spin {spin}: {vals[0]}")
    keep = vals > tol * vals[-1]
    x = v[:, keep] / np.sqrt(vals[keep])
    poles, w = eigh(x.T @ ((h + h.T) / 2) @ x)
    y = x @ w
    return Interior(poles, u.T @ y, xx @ y, float(vals[0]), int(rank))


def _flux(radius, release, energy, real, amp):
    slope = radial.outgoing(radius, energy[..., None] + release)
    beta = np.tile(slope.imag * (fb.KAPPA[1:] / fb.KAPPA[0]), 2) * abs(amp) ** 2
    if not np.isfinite(beta).all() or not np.isfinite(real).all():
        raise ArithmeticError("non-finite response")
    return real - 1j * beta.sum(axis=-1), beta, amp


@dataclass
class Response:
    radius: float
    release: np.ndarray
    grid: np.ndarray
    real: np.ndarray
    amplitude: np.ndarray

    def __post_init__(self):
        n = len(self.grid)
        if (
            not np.isfinite(self.radius)
            or self.radius <= 0
            or self.release.shape != (2,)
            or not np.isfinite(self.release).all()
            or np.any(self.release <= 0)
            or n < 4
            or self.grid.shape != (n,)
            or self.grid[0] != 0
            or self.real.shape != (n,)
            or self.amplitude.shape != (n, 4)
            or not np.isrealobj(self.real)
        ):
            raise ValueError("invalid tensor archive")
        self._slope = CubicSpline(self.grid, self.real, extrapolate=False)
        self._amp = CubicSpline(self.grid, self.amplitude, extrapolate=False)

    def react(self, energy):
        e = np.asarray(energy, dtype=float)
        if not np.isfinite(e).all() or (e < 0).any() or (e > self.grid[-1]).any():
            raise ValueError("outside tabulated tensor energy range")
        return _flux(self.radius, self.release, e, self._slope(e), self._amp(e))

    def save(self, path):
        np.savez_compressed(path, **asdict(self))


def load(path):
    with np.load(path, allow_pickle=False) as a:
        return Response(**{k: (v.item() if v.ndim == 0 else v) for k, v in a.items()})


def outgoing_response(block, energy, source, logder):
    """Solve the sourced outgoing Bloch problem with a low-rank surface update."""
    # source is V_DS times the unit-surface incoming solution, per energy.
    # Columns of edge are surface vectors in the D-sector eigenbasis.
    inv = 1 / (block.poles[:, None] - energy[None, :])
    rhs = -source.T * inv
    g = (block.edge * inv.T[:, None, :]) @ block.edge.T
    system = np.eye(len(block.edge)) - g * logder[:, None, :]
    b = np.linalg.solve(system, (block.edge @ rhs).T[..., None])[..., 0]
    psi = rhs.T + inv.T * ((b * logder) @ block.edge)
    # Independent imaginary part of the second-order self-energy.
    feedback = np.sum(source * psi, axis=1)
    return b, feedback


@dataclass
class Problem:
    space: tensor_basis.Space
    sectors: dict
    radius: float

    @classmethod
    def build(cls, space, **opts):
        return cls(
            space, {s: interior(space, s, **opts) for s in (2, 0, 1)}, opts.get("radius", 40.0)
        )

    @property
    def release(self):
        return self.space.thresholds[0] - self.space.thresholds[1:]

    def solve(self, energy, index=0, eta=0.0256):
        """Direct four-body calculation at a vector of relative energies (MeV)."""
        energy = np.atleast_1d(energy).astype(float)
        if (
            energy.ndim != 1
            or energy.size == 0
            or not np.isfinite(energy).all()
            or np.any(energy < 0)
        ):
            raise ValueError("expected a vector of nonnegative center-of-mass energies")
        s = self.sectors[2]
        mix = tensor_nn.calibrate(float(self.space.cutoffs[index]), eta)
        slope = radial.outgoing(self.radius, energy[:, None] + self.release)
        dd = radial.dd_slope(self.radius, energy)
        psi = s.edge[0] / (s.poles - energy[:, None])
        derivative = 1 / (psi @ s.edge[0])
        incoming = (psi * derivative[:, None]) @ s.transform.T
        feedback = np.zeros(len(energy), complex)
        amps = []
        for spin in (0, 1):
            d = self.sectors[spin]
            matrix = self.space.couplings[spin][index]
            source = mix.strength * ((incoming @ matrix.T) @ d.transform)
            boundary = slope * fb.KAPPA[1:]
            if spin == 0:
                boundary = np.column_stack((fb.KAPPA[0] * dd, boundary))
            b, delta = outgoing_response(d, energy, source, boundary)
            feedback += delta / fb.KAPPA[0]
            amps.append(b[:, -2:])
        # Keep the elastic wave at central order. The imaginary term accounts
        # for the outgoing current at the first non-zero order in the rate.
        ans = _flux(self.radius, self.release, energy, derivative / fb.KAPPA[0], np.hstack(amps))
        err = abs(ans[0].imag - feedback.imag)
        if np.any(err > 1.0e-8 * abs(feedback.imag) + 1.0e-15):
            raise ArithmeticError("tensor current and forward loss disagree")
        return ans, feedback

    def tabulate(self, index=0, eta=0.0256):
        # Interleave withheld nodes with the archive knots.
        nodes = np.linspace(0.0, GRID[-1], 2 * len(GRID) - 1)
        (L, beta, amp), feedback = self.solve(nodes, index, eta)
        response = Response(self.radius, self.release, GRID, L.real[::2], amp[::2])
        fit = response.react(nodes[1::2])
        err = max(
            np.max(abs(v - w[1::2]) / np.maximum(abs(w[1::2]), 1.0e-30))
            for v, w in zip(fit, (L, beta, amp), strict=True)
        )
        if err > 1.0e-7:
            raise ArithmeticError(f"insufficient energy resolution: {err}")
        return response, dict(
            interpolation_error=err,
            flux_residual_fm_inv=np.max(abs(L.imag - feedback.imag)),
            dispersive_diagnostic_fm_inv=feedback[0].real,
        )


def threshold(s):
    """Quintet contributions to the unpolarized identical-beam S factor (keV b)."""
    # fb.threshold only depends on the aggregate entrance L and per-branch beta.
    # Replace the singlet multiplicity by five.
    a, partial = fb.threshold(s)
    return a, 5 * partial


def generate(out, jobs=4, models=None):
    """Build, verify and archive short-range responses at 0–100 eV."""
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    rows = []
    with threadpool_limits(limits=1):
        for name, settings in fb.MODELS.items():
            model = tensor_basis.space(*settings, jobs=jobs) if models is None else models[name]
            checks = fb.CHECKS if name == "primary" else {name: {}}
            for label, options in checks.items():
                prob = Problem.build(model, **options)
                scans = [(label, 0, 0.0256)]
                if label == "primary":
                    scans.extend(
                        [
                            ("soft", 1, 0.0256),
                            ("hard", 2, 0.0256),
                            ("eta_low", 0, 0.0252),
                            ("eta_high", 0, 0.0260),
                        ]
                    )
                for case, index, eta in scans:
                    boundary, diagnostics = prob.tabulate(index, eta)
                    a, partial = threshold(boundary)
                    L, _, _ = boundary.react(0.0)
                    if L.real <= 0 or np.min(partial) <= 0:
                        raise ArithmeticError("unexpected threshold response")
                    parameters = tensor_nn.calibrate(float(model.cutoffs[index]), eta)
                    row = dict(
                        case=case,
                        basis=name,
                        deuteron_size=settings[0],
                        three_body_grid=settings[1],
                        radial_size=settings[2],
                        compact=settings[3],
                        seed=settings[4],
                        largest_fm=settings[5],
                        radius_fm=boundary.radius,
                        degree=options.get("num", 72),
                        width_fm=options.get("width", 7.0),
                        norm_cut=options.get("tol", 1.0e-11),
                        qp_mev=boundary.release[0],
                        qn_mev=boundary.release[1],
                        **asdict(parameters),
                        a_real_fm=a.real,
                        a_imag_fm=a.imag,
                        real_L_fm_inv=L.real,
                        loss_fm_inv=-L.imag,
                        **{k + "_kev_b": v for k, v in zip(BRANCHES, partial, strict=True)},
                        sp_kev_b=partial[::2].sum(),
                        sn_kev_b=partial[1::2].sum(),
                        **diagnostics,
                    )
                    for spin, block in prob.sectors.items():
                        row.update(
                            {
                                f"spin{spin}_" + k: v
                                for k, v in dict(
                                    rank=block.rank,
                                    retained=len(block.poles),
                                    min_norm=block.min_norm,
                                ).items()
                            }
                        )
                    print(case, row["sp_kev_b"], row["sn_kev_b"], flush=True)
                    rows.append(row)
                    boundary.save(out / f"{case}.npz")
            study.save_csv(out / "convergence.csv", rows)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("run/tensor/scattering"))
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args(argv)
    generate(args.out, args.jobs)


if __name__ == "__main__":
    main()
