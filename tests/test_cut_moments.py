"""Independently integrate all source coefficients over the two truncated radii."""

import ctypes
import math
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest
from scipy.special import gammainc, roots_legendre

from cf import restricted_overlap


@pytest.fixture(scope="module")
def kernel(tmp_path_factory):
    directory = tmp_path_factory.mktemp("two_radii")
    src = directory / "wrapper.cpp"
    lib = directory / "moments.so"
    src.write_text(
        '#include "cut_moments.hpp"\n'
        'extern "C" void run(double x, double y, double rho, double sigma, int n, double *p) {\n'
        "    cf_cut::moments(x,y,rho,sigma,n,*reinterpret_cast<double (*)[6][6][6]>(p));\n"
        "}\n"
    )
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++17",
            "-O3",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-shared",
            "-fPIC",
            "-I",
            str(Path(restricted_overlap.__file__).parent),
            str(src),
            "-o",
            str(lib),
        ],
        check=True,
    )
    run = ctypes.CDLL(str(lib)).run
    run.argtypes = [ctypes.c_double] * 4 + [ctypes.c_int, np.ctypeslib.ndpointer(np.float64)]
    run.restype = None

    def call(x, y, rho, degree=5):
        a = np.full((6,) * 3, np.nan)
        run(x, y, rho, math.sqrt((1 - rho) * (1 + rho)), degree, a)
        return a

    return call


def _quadrature(x, y, rho):
    # Fix |Y|=r and n=Y/r. Set t=Z.n and integrate over the perpendicular
    # disk exactly. Its moment of order 2m yields the regularized lower gamma
    # function P(m+1,Q), with Q half the squared disk radius. Gauss-Legendre
    # integration in r and t avoids differentiating either moving boundary.
    nodes, w = roots_legendre(64)
    s = math.sqrt(1 - rho * rho)
    r = x * (1 + nodes[:, None]) / 2
    t = (y * nodes[None, :] - rho * r) / s
    q = y * y * (1 - nodes**2) / (2 * s * s)
    measure = (
        x * y / (2 * s * np.pi) * w[:, None] * w[None, :] * np.exp(-0.5 * (r * r + t * t)) * r * r
    )
    prob = gammainc(1 + np.arange(6)[:, None], q)
    out = np.full((6,) * 3, np.nan)
    # The transverse source is B.B/2 - (n.B)^2/2. A power of n.B in
    # the angular average of exp((r A+t B).n) acts as d/dt.
    for i, j, k in np.ndindex(out.shape):
        if i + j + k > 5:
            continue
        total = 0.0
        for order_v in range(j + 1):
            m = 2 * (j - order_v) + k
            df = math.prod(range(3, 2 * (i + j + k - order_v) + 2, 2))
            for p in range(m // 2 + 1):
                f = math.factorial(m) / math.factorial(m - 2 * p)
                c = math.comb(j, order_v) * (-0.5) ** p * f / (df * math.factorial(p))
                total += c * np.sum(
                    measure * r ** (2 * i + k) * t ** (m - 2 * p) * prob[order_v + p]
                )
        out[i, j, k] = total
    return out


@pytest.mark.parametrize(
    "x,y,rho",
    [
        (1.4, 2.1, 0.0),
        (2.31, 1.77, -0.002),
        (2.2, 2.7, 0.72),
        (1.4, 2.5, -0.93),
        (3.1, 3.4, 0.9),
        (4.3, 2.4, 0.47),
    ],
)
def test_angular_coefficients(kernel, x, y, rho):
    ref = _quadrature(x, y, rho)
    order = np.indices(ref.shape).sum(axis=0)
    for degree in range(6):
        mask = order <= degree
        a = kernel(x, y, rho, degree)
        assert np.isnan(a[~mask]).all()
        np.testing.assert_allclose(a[mask], ref[mask], atol=6e-14, rtol=0)


@pytest.mark.parametrize(
    "x,y,rho",
    [
        (0.8, 1.5, 0.7),
        (3.8, 3.91, -0.996),
        (2.11, 2.11, 0.9999999),
        (2.11, 2.11, 1 - 1.0e-12),
        (2.11, 2.11, 1 - 1.0e-16),
    ],
)
def test_joint_scalar(kernel, x, y, rho):
    mp = restricted_overlap._context(35)
    r = abs(mp.mpf(rho))
    ref = restricted_overlap._joint(mp, mp.mpf(x), mp.mpf(y), r, mp.sqrt(1 - r * r))
    assert abs(kernel(x, y, rho)[0, 0, 0] - float(ref)) < 2e-14


def test_orthogonal_short_radii_keep_high_moments_positive(kernel):
    x, y = 0.002, 0.07
    a = kernel(x, y, 0.0)
    for i in range(6):
        for j in range(6 - i):
            expected = gammainc(i + 1.5, x * x / 2) * gammainc(j + 1.5, y * y / 2)
            assert a[i, j, 0] > 0
            assert a[i, j, 0] == pytest.approx(expected, rel=5e-14, abs=0)
