"""Boundary response near threshold from shifted full-space linear systems."""

from dataclasses import dataclass

import numpy as np

from . import coupled, precision, signature

ENERGY = signature.ENERGY
STEP = 60e-6
LIMIT = 100e-6
WINDOW = (ENERGY, STEP, LIMIT)


@dataclass
class Response:
    J: int
    radius: float
    release: np.ndarray
    coefficients: np.ndarray

    fixed = False
    spinor = True
    react = coupled.Surface.react

    def __post_init__(self):
        q = 3 + self.J
        if (
            self.J not in (0, 2)
            or not np.isfinite(self.radius)
            or self.radius <= 0
            or not np.isrealobj(self.release)
            or not np.isrealobj(self.coefficients)
            or self.release.shape != (2,)
            or not np.isfinite(self.release).all()
            or min(self.release) <= 0
            or self.coefficients.ndim != 3
            or self.coefficients.shape[1:] != (q, q)
            or len(self.coefficients) < 2
            or not np.isfinite(self.coefficients).all()
            or not np.array_equal(self.coefficients, self.coefficients.transpose(0, 2, 1))
        ):
            raise ValueError("invalid shifted response")
        self.channels = np.array([0, 1, 2] if self.J == 0 else [0, 1, 2, 1, 2])
        self.products = list(range(1, q))

    def derivative(self, energy):
        e = np.asarray(energy, float)
        if not e.size or not np.isfinite(e).all() or np.any((e < 0) | (e > LIMIT)):
            raise ValueError("shifted response limited to 0–100 eV")
        y = ((e - ENERGY) / STEP)[..., None, None]
        g = self.coefficients[-1]
        for term in self.coefficients[-2::-1]:
            g = term + y * g
        return np.linalg.inv(g)


def solve(h, n, s, release, fac, *, jobs=1, iterations=3, order=3):
    """Direct solution at 40 eV and symmetric inverse moments through degree 2*order+1."""
    if order < 1 or fac.energy != ENERGY:
        raise ValueError("invalid energy expansion")
    j = len(s) - 3
    d, diag, x = precision.refine(
        h,
        n,
        s,
        ENERGY,
        iterations=iterations,
        jobs=jobs,
        correction=fac.solve,
        return_response=True,
    )
    diag.pop("solve_rcond")
    diag.update(fac.stats(len(h)))
    diag["signature_residual"] = fac.check(h, n, len(h))
    terms = [np.linalg.inv(d)]
    y = STEP * (n @ x)
    terms.append(x.T @ y)
    for _ in range(order):
        x = fac.solve(y)
        terms.append(x.T @ y)
        y = STEP * (n @ x)
        terms.append(x.T @ y)
    terms = np.array(terms)
    terms = (terms + terms.transpose(0, 2, 1)) * 0.5
    response = Response(j, 40.0, release, terms)
    diag["last_moment_ratio"] = np.linalg.norm(terms[-1]) / np.linalg.norm(terms[0])
    grid = np.linspace(0, LIMIT, 41)
    reference = response.react(grid)
    lower = Response(j, 40.0, release, terms[:-2])
    diag["moment_flux_change"] = np.max(abs(lower.react(grid)[1] / reference[1] - 1))
    diag["current_residual"] = np.max(abs(reference[0].imag + reference[1].sum(axis=1)))
    if (
        np.any(reference[1] <= 0)
        or np.any(reference[0].real <= 0)
        or diag["moment_flux_change"] > 1.0e-7
        or diag["last_derivative_change"] > 1e-7
        or diag["refined_residual"] > 1e-7
    ):
        raise ArithmeticError(f"unreliable local response {diag}")
    return response, diag


def endpoint(h, n, s, boundary, energy, jobs):
    """Independent pivoted, refined solve, without the signed preconditioner."""
    d, info = precision.refine(h, n, s, energy, iterations=3, jobs=jobs)
    diff = boundary.derivative(energy) - d
    return dict(
        energy_ev=energy * 1.0e6, derivative_error=np.linalg.norm(diff) / np.linalg.norm(d), **info
    )


def perturb(h, n, s, surface, fac, jobs, seed=607):
    """Resolve one reproducible symmetric one-ulp perturbation of both inputs."""
    rng = np.random.default_rng(seed)

    def change(a):
        direction = rng.choice([-1.0, 1.0], len(a))
        b = np.empty_like(a, order="C")
        for i in range(0, len(a), 128):
            sl = slice(i, i + 128)
            aim = np.copysign(np.inf, direction[sl, None] * direction[None, :])
            b[sl] = np.nextafter(a[sl], aim)
            b[sl][a[sl] == 0] = 0
        return b

    d, info = precision.refine(change(h), change(n), s, ENERGY, jobs=jobs, correction=fac.solve)
    original = surface.derivative(ENERGY)
    terms = surface.coefficients.copy()
    g = np.linalg.inv(d)
    terms[0] = (g + g.T) * 0.5
    modified = Response(surface.J, surface.radius, surface.release, terms)
    beta = surface.react(ENERGY)[1]
    return dict(
        J=surface.J,
        seed=seed,
        energy_ev=ENERGY * 1e6,
        relative_derivative_change=np.linalg.norm(d - original) / np.linalg.norm(original),
        max_partial_current_change=np.max(abs(modified.react(ENERGY)[1] / beta - 1)),
        refined_residual=info["refined_residual"],
    )
