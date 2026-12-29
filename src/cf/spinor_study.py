"""Scatter antisymmetrized S,D cluster products and scan the internal space."""

import argparse
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, cholesky, eigh, solve, solve_triangular
from scipy.linalg.lapack import dpocon, dsygst
from threadpoolctl import threadpool_limits

from . import coupled as c
from . import coupled_study, spinors, study
from . import four_body as fb
from . import tensor_radial as rad


def build(
    J, matrices, E, widths, compact, *, num=64, radius=40.0, width=7.0, rcond=1e-7, indices=None
):
    """Replace the infinite free-channel radial kernels by finite-interval ones."""
    if J not in (0, 2) or compact < 0 or num <= 2:
        raise ValueError("invalid scattering sector")
    channels = [0, 1, 2] if J == 0 else [0, 1, 2, 1, 2]
    if indices is None:
        indices = np.arange(len(widths))
    if (
        len(indices) == 0
        or len(set(indices)) != len(indices)
        or min(indices) < 0
        or max(indices) >= len(widths)
        or len(channels) * len(widths) + (J + 2) * compact > matrices.shape[1]
    ):
        raise ValueError("inconsistent selection of cluster functions")
    pick = np.concatenate(
        [i * len(widths) + indices for i in range(len(channels))]
        + [len(channels) * len(widths) + np.arange((J + 2) * compact)]
    )
    N, H, B = matrices[:, pick[:, None], pick]
    t = np.array([2 * E[0], E[1], E[2]])
    transforms = []
    free = []
    ranks = []
    ww = widths[indices]
    for j, ch in enumerate(channels):
        ell = J if ch else 0
        n, k, q = rad.direct(ww, ch, ell)
        block = slice(j * len(ww), (j + 1) * len(ww))
        H[block, block] -= fb.KAPPA[ch] * k + fb.CHARGE[ch] * q + t[ch] * n
        N[block, block] -= n
        n, k, q, u, x, rank = rad.project(radius, ww, ch, ell, num, width, rcond)
        a = c._power(n, -0.5)
        transforms.append(x @ a)
        free.append((a.T @ (fb.KAPPA[ch] * k + fb.CHARGE[ch] * q) @ a + t[ch] * np.eye(num), u @ a))
        ranks.append(rank)

    def project(a):
        # No contraction of the already compact rows.
        x = block_diag(*transforms)
        y = a[: len(x), len(x) :]
        z = x.T @ y
        return np.block([[x.T @ a[: len(x), : len(x)] @ x, z], [z.T, a[len(x) :, len(x) :]]])

    N, H, B = map(project, (N, H, B))
    surface = np.zeros((len(channels), len(N)))
    for j, (k, u) in enumerate(free):
        p = slice(j * num, (j + 1) * num)
        N[p, p] += np.eye(num)
        H[p, p] += k
        surface[j, p] = u
    n = c._symmetric(N)
    H = c._symmetric(H) - t[0] * n
    if len(pick) < 1 or min(ranks) < 1:
        raise ArithmeticError("empty radial basis")
    return H, n, c._symmetric(B), surface, min(ranks)


def resolve(J, block, E, strength=0.0, radius=40.0):
    """No metric eigenvectors removed. Check the resulting inverse on boundary sources."""
    h, n, v, s, rank = block
    if strength:
        h = h + strength * v
    lower = cholesky(n, lower=True)
    reciprocal, info = dpocon(lower, np.linalg.norm(n, 1), uplo="L")
    if info or reciprocal <= 0:
        raise ArithmeticError("ill-defined norm")
    a, info = dsygst(h, lower, lower=1)
    if info:
        raise ArithmeticError("generalized reduction failed")
    vals, x = eigh(a, lower=True, driver="evd", overwrite_a=True)
    edge = solve_triangular(lower, s.T, lower=True).T @ x
    e = 40.0e-6
    response = solve_triangular(lower.T, x @ (edge / (vals - e)).T)
    residual = np.linalg.norm(h @ response - e * (n @ response) - s.T) / np.linalg.norm(s)
    if not residual < 1.0e-6:
        raise ArithmeticError(f"large surface residual {residual}")
    surface = c.Surface(J, radius, 2 * E[0] - np.array(E[1:]), vals, edge, spinor=True)
    return surface, dict(
        rank=len(n),
        radial_rank=rank,
        norm_rcond=reciprocal,
        surface_residual=residual,
        min_abs_pole_mev=min(abs(vals)),
    )


SIZES = (48, 96, 192, 320, 448, 600, 736, 896)
DEGREE = 64


def configurations(sizes=SIZES):
    configs = {("primary" if i == sizes[-1] else f"n{i:04d}"): (5, 3, i, 15, DEGREE) for i in sizes}
    for nd, nt in ((4, 2), (6, 4), (7, 5)):
        configs[f"internal{nd}{nt}"] = (nd, nt, 192, 15, DEGREE)
    for nr in (9, 11, 13, 17, 19, 21):
        configs[f"radial{nr}"] = (5, 3, 192, nr, DEGREE)
    for num in (40, 48, 56, 80):
        configs[f"degree{num}"] = (5, 3, 192, 15, num)
    return configs


def sequence(configs):
    # n0192 is the common intersection of the four one-variable scans.
    for name, index, prefix in (
        ("compact", 2, "n"),
        ("intrinsic", 0, "internal"),
        ("relative", 3, "radial"),
        ("polynomials", 4, "degree"),
    ):
        points = [
            (par[index], key)
            for key, par in configs.items()
            if key == "n0192" or key.startswith(prefix) or (name == "compact" and key == "primary")
        ]
        for size, key in sorted(points):
            yield dict(series=name, case=key, size=size)


def radial_widths(nr=15):
    # Preserve the original length scales exactly when inserting midpoints.
    w = 1 / np.geomspace(0.60, 12.0, 15) ** 2
    ix = np.array([4, 9, 1, 12, 6, 7])
    return np.r_[w, np.sqrt(w[ix] * w[ix + 1])][:nr]


def restrict(nr):
    # Start with 9 widths, insert additional interior widths in pairs.
    order = [0, 2, 4, 6, 7, 8, 10, 12, 14, 1, 13, 3, 11, 5, 9, 15, 16, 17, 18, 19, 20]
    return np.sort(order[:nr])


def calculate(J, mat, E, widths, config, *, strength=0.0):
    _, _, nc, nr, num = config
    block = build(J, mat, E, widths, nc, num=num, indices=restrict(nr))
    return resolve(J, block, E, strength)


def report(key, config, pair, checks):
    nd, nt, nc, nr, num = config
    E = checks[0]["energies"]
    row = dict(
        case=key,
        nd=nd,
        nt=nt,
        compact=nc,
        nr=nr,
        degree=num,
        radius_fm=40.0,
        deuteron_mev=-E[0],
        triton_mev=-E[1],
        helion_mev=-E[2],
        alpha_mev=-pair[0].poles[0] - 2 * E[0],
        qp_mev=pair[0].release[0],
        qn_mev=pair[0].release[1],
    )
    parts = []
    for state, diag in zip(pair, checks, strict=True):
        prefix = f"j{state.J}_"
        a, partial = fb.threshold(state)
        parts.extend((2 * state.J + 1) * partial)
        L, beta, _ = state.react(np.linspace(0.0, 1.0e-4, 41))
        if np.any(beta <= 0) or np.any(L.real <= 0):
            raise ArithmeticError("check nonresonant boundary assumptions")
        row.update({prefix + k: v for k, v in diag.items() if k != "energies"})
        row[prefix + "flux_error"] = np.max(abs(L.imag + beta.sum(axis=1)))
        row[prefix + "real_a_fm"] = a.real
        row[prefix + "imag_a_fm"] = a.imag
    row.update({k + "_kev_b": v for k, v in zip(coupled_study.LABELS, parts, strict=True)})
    row.update(sp_kev_b=sum(parts[::2]), sn_kev_b=sum(parts[1::2]))
    return row


def write(out, configs, solutions):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    data = []
    for key, config in configs.items():
        pair, checks = zip(*[solutions[key, j] for j in (0, 2)], strict=True)
        row = report(key, config, pair, checks)
        data.append(row)
        c.save(out / (key + ".npz"), pair)
        if key == "primary":
            study.save_csv(out / "beam.csv", coupled_study.beam(pair))
    study.save_csv(out / "convergence.csv", data)
    study.save_csv(out / "sequence.csv", list(sequence(configs)))


def direct_metrics(surface, derivative, residual):
    """Compare boundary values from a symmetric linear solve and the stored poles."""
    d = surface.derivative(40.0e-6)
    mismatch = np.linalg.norm(d - derivative) / np.linalg.norm(derivative)
    if not (residual < 1e-6 and mismatch < 1e-6):
        raise ArithmeticError("independent boundary check failed")
    return dict(
        J=surface.J,
        energy_ev=40.0,
        dimension=len(surface.poles),
        direct_residual=residual,
        relative_derivative_error=mismatch,
    )


def direct_check(surface, block):
    h, n, _, s, _ = block
    a = h - 40.0e-6 * n
    x = solve(a, s.T, assume_a="sym")
    return direct_metrics(
        surface, np.linalg.inv(s @ x), np.linalg.norm(a @ x - s.T) / np.linalg.norm(s)
    )


def generate(out, jobs):
    configs = configurations()
    solutions = {}
    direct = []
    with threadpool_limits(limits=1):
        for nd, nt in ((4, 2), (5, 3), (6, 4), (7, 5)):
            widths = radial_widths(21 if nd == 5 else 15)
            fit, cluster = spinors.states(nd, nt, jobs)
            subset = {k: v for k, v in configs.items() if v[:2] == (nd, nt)}
            E = np.array([x.energy for x in cluster])
            for j in (0, 2):
                mat = spinors.matrices(
                    j, cluster, widths, max(v[2] for v in subset.values()), fit, jobs
                )
                for k, config in subset.items():
                    surface, diag = calculate(j, mat, E, widths, config)
                    if k == "primary":
                        block = build(
                            j, mat, E, widths, config[2], num=config[4], indices=restrict(config[3])
                        )
                        direct.append(direct_check(surface, block))
                        del block
                    solutions[k, j] = (surface, dict(diag, energies=E))
                    print(k, j, diag, flush=True)
                del mat
        write(out, configs, solutions)
        study.save_csv(Path(out) / "direct.csv", direct)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--out", default="run/resolved/spinors/scattering")
    args = p.parse_args(argv)
    generate(args.out, args.jobs)


if __name__ == "__main__":
    main()
