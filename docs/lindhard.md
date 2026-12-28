# How sensitive is fusion to the short-range response?

A metallic screening length inferred from electronic bands constrains the response to *slowly varying* electric potentials. Strong compression of two deuterons probes much shorter length scales. The [Lindhard control](../src/cf/lindhard.py) keeps the calculated long-wavelength susceptibility fixed and varies how the electrons respond to large wave numbers. It tests the sensitivity of the [pair model](pair.md) to that extrapolation.

## What is calculated and what is assumed

Write $C=e^2/(4\pi\epsilon_0)$ in eV Å, $g$ for the spin-summed density of states per volume per eV at the chemical potential and $\kappa^2=4\pi Cg$. In a metal, the static independent-particle response approaches $-g$ for small nonzero wave vector. [Herbst and Levitt, Eqs. 38–44](https://arxiv.org/pdf/2009.01665#page=7) discuss this limit and why microscopic fields matter at larger wave vector.

The usual Yukawa extrapolation assumes a constant response $-g$ at all wave numbers. Here the shape comes from a three-dimensional, homogeneous, zero-temperature electron gas. For $z=q/(2k_F)$ use the [static Lindhard function](https://www.phys.ufl.edu/~maslov/phz7427/7427_notes_ee.pdf#page=7), also derived by [Mihaila](https://arxiv.org/abs/1111.5337),

$$
L(z)=\frac12+\frac{1-z^2}{4z}\log\left|\frac{1+z}{1-z}\right|,
\qquad L(0)=1,\qquad L(1)=\frac12.
$$

The characteristic wave number is $k_F=(3\pi^2 n)^{1/3}$ with $n$ the number of electrons treated explicitly in the electronic calculation divided by its cell volume. This count includes semicore states for some pseudopotentials. These electrons need not behave as mobile carriers. The resulting $k_F$ sets a **shape scale** and is independent of the response amplitude $g$ obtained from the bands. The effective response $-gL$ thus borrows a free-gas shape with a separately determined normalization. The electronic occupation smearing used for $g$ does not enter the zero-temperature shape.

In the static random phase approximation the effective interaction in Fourier space is

$$
W(q)=\frac{4\pi C}{q^2+\kappa^2 L(q/2k_F)}.
$$

This model retains neither the actual band matrix elements at finite wave vector nor the crystal's dielectric matrix. It omits local fields, nonlinear electronic rearrangement, dynamical screening and changes in the host near coalescence. See the [GPAW derivation of microscopic dielectric response](https://gpaw.readthedocs.io/documentation/tddft/dielectric_response.html) for the distinction. This control compares two continuations of the same bulk response. Agreement would leave errors common to both untested.

## Real-space interaction and contact shift

Extract the bare Coulomb pole before integrating. Define $H(q)=\kappa^2 L/(q^2+\kappa^2 L)$ and $\operatorname{sinc}(x)=\sin(x)/x$. The regular energy reduction $B$ satisfies

$$
W(r)=\frac Cr-B(r),\qquad
B(r)=\frac{2C}{\pi}\int_0^\infty H(q)\operatorname{sinc}(qr)\,dq.
$$

The function `contact_shift_ev` gives $B(0)$ in eV **before** matching to the crystal spring. Since $L(z)$ decreases from 1 to 0, $0<B(0)<C\kappa$. Replacing $L$ by 1 gives the Yukawa potential and exactly $B(0)=C\kappa$. A smaller $B(0)$ alone does not determine the rate. The entire barrier between the nominal site and contact contributes, and the nonanalytic derivative at $2k_F$ gives oscillatory terms in real space.

For $r<d$ add $W(r)-W(d)-(r-d)W'(d)-(r-d)^2 W''(d)/2$ to the harmonic potential in the [radial solver](pair.md). At and beyond $d$ use the harmonic potential alone. This preserves the site value, slope and curvature. The correction can be signed because of Friedel oscillations. The implementation retains that sign and rejects a resolved lower minimum inside the input separation. The shift must not also be added as a kinetic energy or applied as a second tunneling factor.

## Fourier quadrature

Use $Q=\max(2k_F,\sqrt{2k_F\kappa})$, $x=q/Q$, $y=Qr$, $u=2k_F/Q$ and $a=(\kappa/Q)^2$. For $z>1$ the expansion

$$
L(z)=\sum_{j=1}^\infty\frac{z^{-2j}}{(2j-1)(2j+1)}
$$

avoids subtractive cancellation at high $z$. It also gives $H(Qx)=A x^{-4}+D x^{-6}+E x^{-8}+O(x^{-10})$, with $A=au^2/3$, $D=au^4/15$, $E=au^6/35-A^2$. To avoid imposing a hard cutoff on the entire integrand, remove

$$
G(x)=\frac{A}{(1+x^2)^2}+\frac{D+2A}{(1+x^2)^3}
+\frac{E+3D+3A}{(1+x^2)^4}.
$$

Each term has an analytic sine transform of the form

$$
\frac{2}{\pi}\int_0^\infty\frac{\sin(xy)}{x(1+x^2)^j}\,dx
=1-\exp(-y)P_j(y).
$$

The polynomial coefficients are in `_POLY`. They follow by differentiating with respect to $y$, evaluating the cosine transform and integrating back from zero. Only $H-G$, which decays as $x^{-10}$, is truncated at $x=20$. Gauss–Legendre quadrature with $x=u(1\pm t^3)$ on either side of $u$ resolves the logarithmic derivative. Composite panels above $2u$ resolve the fastest sine oscillations. The code restores the analytic contribution, divides by $y$ and uses the analytic limit at $y=0$.

A cubic spline tabulates $B(r)$ through $d$ with maximum dimensionless spacing $\Delta y=0.035$. Its left derivative vanishes by symmetry. Its right second derivative is calculated by differentiating the transform under the integral. The bare $C/r$ remains analytic, including on the logarithmic inner mesh used for nuclear contact.

## Numerical checks

Run `python -m pytest tests/test_lindhard.py`. The tests use an independent adaptive integration of the unsubtracted formula at the origin and several radii, including a semi-infinite sine transform. They also check the site curvature, the Coulomb pole and behavior at extreme wave numbers.

For an illustrative separation of 2.86 Å, 37 meV, $\kappa^{-1}=0.4$ Å and $k_F=2.7$ Å⁻¹, changing the residual cutoff from 20 to 40, quadrature order from 20 to 30 and spline spacing from 0.035 to 0.0175 together changed the first 12 log₁₀ rates by at most 0.0000012. Halving the radial grid spacing from 0.003 to 0.0015 Å separately changed them by at most 0.0000030. These are discretization checks at one point. They do not quantify the uncertainty in the electronic model.

```python
from cf import lindhard, pair

ell, kf = 0.4, 2.7
print(lindhard.contact_shift_ev(ell, kf))
spectrum = lindhard.solve(2.86, 37.0, ell, kf)
print(pair.thermal_log10_rate(spectrum, 300.0))
```
