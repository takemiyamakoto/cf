# How accurately do the open Gaussians reach the join?

The [free-channel calculation](../src/cf/free_join.py) checks a necessary part of radial matching. It turns off nuclear interactions, antisymmetrization between clusters, rearrangement and coupling to closed channels. The kinetic, centrifugal and point-Coulomb terms remain. This permits a direct comparison with a regular radial solution for each open wave on the **inner** interval. There is no exterior propagation in this check.

The 15 original Gaussian lengths range from 0.60 to 12 fm. When the join moves well beyond 12 fm, representing an increasing entrance function or oscillatory outgoing-channel standing waves using only decaying Gaussians can dominate the error. We append lengths 15, 22 and 36 fm in that order. Those values were chosen by examining the free response over 22–32 fm and the conditioning of the finite overlap. The calibration uses no crystal fusion rates.

## Independent reference

In a channel with $\kappa=\hbar^2/(2\mu)$, charge coefficient $q$ and relative energy $\varepsilon$, the reduced radial function obeys

$$
u''(r)=\left[\frac{\ell(\ell+1)}{r^2}+\frac{q}{\kappa r}-\frac{\varepsilon}{\kappa}\right]u(r).
$$

The entrance energy is the supplied collision energy. The product channels receive the corresponding branch release as well. The entrance has $\ell=0$ in both spins. Both product channels have $\ell=0$ in spin zero and $\ell=2$ in spin two. Spin multiplicities give identical uncoupled radial equations, leaving five distinct tests per radius and width count.

Write $s$ for the join, $x=r/s$ and $u=x^{\ell+1}\sum_{n=0}^\infty c_n x^n$. Taking $c_{-1}=0$ and $c_0=1$ gives

$$
c_n=\frac{qs c_{n-1}-\varepsilon s^2 c_{n-2}}{\kappa n(n+2\ell+1)},\qquad
G_{\mathrm{reg}}=\frac{u(s)}{\kappa u'(s)}
=\frac{s\sum_n c_n}{\kappa\sum_n(n+\ell+1)c_n}.
$$

This also covers the zero-energy Coulomb entrance. The unforced solution in each product channel is regular at the origin. The physical outgoing condition belongs to the coupled scattering calculation.

## Finite Gaussian calculation

Use the [same normalized reduced Gaussians](radial_precision.md) as in the four-body kernels. For $w=1/L^2$ in fm⁻²,

$$
g_w(r)=\sqrt{\frac{2w^{\ell+3/2}}{\Gamma(\ell+3/2)}}\,r^{\ell+1}e^{-wr^2/2}.
$$

Integrate directly on $[0,s]$. Analytic moments of $x^n e^{-z x^2}$, $z=(w_i+w_j)s^2/2$, give the mass matrix $N$, the derivative-plus-centrifugal matrix $K$ and the $1/r$ matrix $V$. When $z<1$, use downward recurrence from two incomplete gamma integrals to avoid cancellation. With $e_i=g_{w_i}(s)$ the approximate response is

$$
G_{\mathrm{G}}=e^T(\kappa K+qV-\varepsilon N)^{-1}e .
$$

The report gives $|G_{\mathrm{G}}/G_{\mathrm{reg}}-1|$ and the reciprocal infinity-norm condition number $1/(\|N\|_\infty\|N^{-1}\|_\infty)$. The latter is specific to the finite, free Gaussian block. Small errors close to a zero or pole of $G_{\mathrm{reg}}$ can appear large in this relative comparison. The code verifies positive definiteness of the starting Gram matrix and all its bordered extensions. It evaluates the moments, inverses, updates, series and error ratios with 50 requested decimal digits plus 25 guard digits by default. Widths, physical constants and supplied energies are binary64 inputs. Output columns are rounded to binary64.

A good free response does not establish positive norm in the antisymmetrized calculation, control exchange tails outside the join or guarantee convergence of a reaction current. The [coupled overlap and radius tests](integrals.md#why-the-original-overlap-failed) remain necessary.

## Zero-energy check

For the ninth internal-grid extension the two release energies are 4.0663076080 and 3.3379670945 MeV. At each width count the maxima include the entrance and both partial waves for both exits. The full scan covers every integer radius from 22 through 32 fm. The last column is the smallest reciprocal Gram condition number over that domain.

| Lengths | Added length in this step | Largest relative error at 26 fm | Largest relative error in full scan | Minimum reciprocal condition number |
| ---: | ---: | ---: | ---: | ---: |
| 15 | — | 6.87% | 1,109% | 6.42 × 10⁻¹⁰ |
| 16 | 15 fm | 0.399% | 85.9% | 6.23 × 10⁻¹² |
| 17 | 22 fm | 0.00118% | 0.600% | 1.13 × 10⁻¹⁴ |
| 18 | 36 fm | 0.000340% | 0.0458% | 8.24 × 10⁻¹⁹ |

For 18 lengths, the reciprocal condition number rises from 8.24 × 10⁻¹⁹ at 22 fm to 1.36 × 10⁻¹⁵ at 26 fm and 4.23 × 10⁻¹³ at 30 fm. Thus extending the basis improves the free response while making the overlap problem more demanding at the shorter joins.

## Reproduction

From an [installed checkout](../README.md#run-it), use the two calculated release energies in MeV. For example, for the ninth internal-grid extension,

```python
from pathlib import Path
from cf import free_join, study

release = (4.066307608029307, 3.3379670944644033)
rows = free_join.scan(release)
study.save_csv(Path("free_join.csv"), rows)
```

Run `python -m pytest -q tests/test_free_join.py` to compare the series with Coulomb functions and Bessel functions, and the weak form with independent Gauss–Legendre quadrature and a QR factorization of sampled Gaussians. A further test repeats the most poorly conditioned radius at 100 eV using two precision settings.
