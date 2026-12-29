"""Independent box Hamiltonian and projection checks for the iterated tensor fit."""

import numpy as np
import pytest
from scipy.integrate import simpson
from scipy.linalg import cholesky_banded
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh, spsolve
from threadpoolctl import threadpool_limits

from cf.coupled_nn import calibrate, s_cluster, waves


def _box(fit, step):
    # Symmetric two-channel Hamiltonian on reduced (u_i, w_i) pairs with a
    # Dirichlet wall. This calculation uses neither the regular variables
    # nor the solution or matching conditions from solve_bvp.
    radius = 64.0
    r = np.arange(1, round(radius / step)) * step
    t = 41.47 / step**2
    vc = fit.central * np.exp(-((fit.central_cutoff * r / 2) ** 2))
    vt = fit.strength * r**2 * np.exp(-((fit.cutoff * r / 2) ** 2))
    diagonal = np.column_stack((vc, vc + 6 * 41.47 / r**2 - 2 * vt)).ravel() + 2 * t
    first = np.zeros(len(diagonal) - 1)
    first[::2] = np.sqrt(8) * vt
    h = diags(
        [-t, first, diagonal, first, -t],
        [-2, -1, 0, 1, 2],
        shape=(len(diagonal), len(diagonal)),
        format="csc",
    )
    energies, states = eigsh(h, k=1, sigma=-2.2, v0=np.ones(len(diagonal)))
    energy = energies[0]
    # A successful Cholesky factorization excludes any lower eigenvalue
    # farther than 10⁻⁷ MeV from the eigenpair selected by shift-invert.
    band = np.array([diagonal - energy + 1e-7, np.r_[first, 0], np.full(len(diagonal), -t)])
    cholesky_banded(band, lower=True)
    # Pin one S-wave degree of freedom. Positivity on this codimension-one
    # subspace excludes a second bound level by eigenvalue interlacing.
    pivot = 2 * (round(1.5 / step) - 1)
    band[0] = diagonal
    band[1, pivot - 1 : pivot + 1] = 0
    band[2, [pivot - 2, pivot]] = 0
    cholesky_banded(band, lower=True)
    # Other triplet-isosinglet partial waves have L≥2. Since V_T < 0 and
    # max eig(S₁₂)=2, even their most attractive radial bound is positive.
    lower = 2 * t + vc + 2 * vt + 6 * 41.47 / r**2
    cholesky_banded(np.array([lower, np.full_like(r, -t)]), lower=True)
    u, w = states[:, 0].reshape(-1, 2).T * np.sign(states[0, 0]) / np.sqrt(step)
    tail = round(18 / step) - 1
    x = np.sqrt(-energy / 41.47) * r[tail]
    a_s = np.exp(x) * u[tail]
    eta = w[tail] / u[tail] / (1 + 3 / x + 3 / x**2)

    # At E=0 fix u(R)=1 and eliminate w(R) via the exact exterior power law.
    h[-1, -1] -= t * (r[-1] / radius) ** 2
    rhs = np.zeros(len(diagonal))
    rhs[-2] = t
    u0, w0 = spsolve(h, rhs).reshape(-1, 2).T
    a = radius - step / (1 - u0[-1])
    scale = 1 - radius / a
    integrand = (1 - r / a) ** 2 - scale**2 * (u0**2 + w0**2)
    w_end = scale * w0[-1] * (r[-1] / radius) ** 2
    effective = 2 * (simpson(np.r_[1, integrand, -(w_end**2)], dx=step) - radius * w_end**2 / 3)
    return np.array([-energy, a_s, eta, (w @ w) * step, a, effective])


@pytest.mark.parametrize(
    "cutoff,eta,fit_scattering",
    [
        (1.29624, 0.0256, False),
        (1.0, 0.0256, False),
        (1.6, 0.0256, False),
        (1.29624, 0.0252, False),
        (1.29624, 0.0260, False),
        (1.29624, 0.0256, True),
        (1.0, 0.0256, True),
        (1.6, 0.0256, True),
    ],
)
def test_recover_observables_and_exclude_deeper_levels(cutoff, eta, fit_scattering):
    with threadpool_limits(limits=1):
        fit = calibrate(cutoff, eta, fit_scattering=fit_scattering)
        coarse = _box(fit, 0.02)
        fine = _box(fit, 0.01)
    if fit_scattering:
        assert fit.scattering_length_fm == pytest.approx(5.419, abs=1e-8)
    else:
        assert fit.central_cutoff == pytest.approx(1.29624)
    expected = [
        2.224575,
        fit.asymptotic_s,
        eta,
        fit.d_probability,
        fit.scattering_length_fm,
        fit.effective_range_fm,
    ]
    np.testing.assert_allclose((4 * fine - coarse) / 3, expected, rtol=5e-7, atol=0)


def test_normalization_and_scalar_projection():
    fit = calibrate()
    r = np.linspace(0, 80, 8001)
    u, w = waves(fit, r)
    assert u[0] == w[0] == 0
    assert simpson(u**2 + w**2, x=r) == pytest.approx(1, abs=1e-9)
    assert simpson(w**2, x=r) == pytest.approx(fit.d_probability, abs=1e-9)
    cluster = s_cluster(fit)
    assert cluster.energy == -fit.binding_mev
    a = cluster.widths[:, 0, 0]
    metric = (2 * np.sqrt(a[:, None] * a) / (a[:, None] + a)) ** 1.5
    assert cluster.coeff @ metric @ cluster.coeff == pytest.approx(1, abs=1e-12)
    jacobi = r / np.sqrt(2)
    gaussians = (a[:, None] / np.pi) ** 0.75 * np.exp(-a[:, None] * jacobi**2 / 2)
    projected = cluster.coeff @ gaussians * jacobi * np.sqrt(4 * np.pi / np.sqrt(2))
    overlap = simpson(projected * u, x=r) / np.sqrt(1 - fit.d_probability)
    assert 0.99999 < overlap <= 1.0


def test_decoupled_limit():
    fit = calibrate(eta=0)
    assert fit.strength == pytest.approx(0, abs=1e-10)
    assert fit.d_probability < 1e-18
    assert fit.central == pytest.approx(-67.655807, abs=1e-6)


def test_bad_arguments():
    with pytest.raises(ValueError):
        calibrate(cutoff=0)
    with pytest.raises(ValueError):
        calibrate(eta=np.nan)
    with pytest.raises(ValueError):
        waves(calibrate(), [-1.0, 1.0])
    with pytest.raises(ValueError):
        s_cluster(calibrate(), count=0)
