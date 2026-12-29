# Projecting the open radial channels

The [radial solver](../src/cf/radial_projection.py) represents each open channel by regular functions on $[0,R]$, usually with $R=40$ fm. It projects microscopic corrections onto this basis. The free kinetic, centrifugal and point Coulomb operators on the finite interval are evaluated analytically.

## Free weak form

For $\ell=0,2$ let $a=\ell+1$, $b=2a$, $t=r/R$, $P_i(t)=P_i^{(0,b)}(2t-1)$ and

$$
u_i(r)=e_i t^a P_i(t),\qquad e_i=\sqrt{(2i+b+1)/R}.
$$

The mass matrix $F$ is the identity and $u_i(R)=e_i$. Let $\kappa=\hbar^2/(2\mu)$ and $q$ be the point Coulomb coefficient in MeV fm. For $i\ge j$ define $s=(-1)^{i+j}\binom{j+b}{j}/\binom{i+b}{i}$. The symmetric free matrix without the channel threshold is

$$
K_{ij}=e_i e_j\left[
\frac{\kappa}{R}\left(a+j(j+b+1)\left(1+\frac{s}{b+1}\right)\right)
+q\frac{s}{b}\right].
$$

In the integral of $t^{b-1}P_iP_j$, orthogonality against weight $t^b$ leaves only the constant $P_j(0)$ from the second polynomial. For the kinetic term, integration by parts retains the derivative at the free boundary. The centrifugal term cancels the second derivative of $t^a$ and orthogonality leaves a single interior contribution proportional to $P_j'(0)$.

## Two projections

Write $g_x(r)=\sqrt{2x^p/\Gamma(p)}\,r^a\exp(-xr^2/2)$ for a normalized reduced Gaussian with $p=\ell+3/2$. For the mass projection $L_o$, continue $u_i$ by zero beyond $R$. The cross matrix $C_{xi}=\int_0^R g_x u_i\,dr$ ends at $R$ while the Gaussian Gram matrix extends to infinity.

$$
G_{xy}=\left(\frac{2\sqrt{xy}}{x+y}\right)^p,\qquad L_o=G^{-1}C .
$$

For the energy projection $L_q$, let $d>0$ be the complete shift in MeV, including the channel threshold relative to the entrance. Use the full Gaussian weak form

$$
B_{xy}=G_{xy}\left[d+\kappa(2a+1)\frac{xy}{x+y}
+q\sqrt{\frac{x+y}{2}}\frac{\Gamma(p-1/2)}{\Gamma(p)}\right].
$$

The cross integral uses ordinary first derivatives on $[0,R]$. Integrating the derivative onto $g_x$ gives

$$
D_{xi}=\kappa g'_x(R)e_i+
\int_0^R g_x u_i\left[d+\kappa((2a+1)x-x^2r^2)+q/r\right]dr,\qquad
L_q=B^{-1}D.
$$

There is no derivative of a jump at $R$. Equivalently, the energy projection pairs the separate interior value and derivative functions with those of the Gaussian. This avoids assigning finite kinetic energy to a discontinuous zero extension.

The [implementation](../src/cf/radial_projection.py) expands $P_i$ in exact integer coefficients. For $z=xR^2/2$, the moments $M_n=\int_0^1 t^n e^{-zt^2}\,dt$ start with the two highest powers from the lower incomplete gamma function. The downward recurrence $M_n=(2zM_{n+2}+e^{-z})/(n+1)$ adds positive numbers. The precision budget includes the coefficient one-norm, the estimated infinity-norm condition number of the Gaussian Gram matrix and 28 guard digits. Only the final projection coefficients are rounded to binary64. Increasing the basis appends columns, so nearby orders share a cached calculation.

## Recombination and checks

For an open-channel norm block use $F+L_o^T(N_{\rm mic}-G)L_o$. Computing the two large projected terms separately can destroy small positive eigenvalues by cancellation. In a 15-width, order-64 S-wave check, directly forming $F-L_o^T G L_o$ in double precision gave a spurious minimum eigenvalue of about $-5\times10^{-10}$ even though the analytic complement is positive semidefinite. Projecting the difference first reduces this cancellation. The assembled system still needs its own conditioning and definiteness checks.

For a shifted Hamiltonian $Q=H+\lambda N$ the analogous free block is $K+dF$ and the projected correction is $L_q^T(Q_{\rm mic}-B)L_q$. The physical Hamiltonian is then $Q-\lambda N$. Using two different projections is a numerical control. At finite order it depends on the shift and need not reproduce a single variational subspace.

The [tests](../tests/test_radial_projection.py) compare both normal equations against Gauss–Legendre quadrature at orders 40 and 64, check the free boundary response against regular Coulomb and spherical Bessel solutions, and compare a sensitive mass projection against an independent high-precision error-function integral and linear solve. Run `python -m pytest -q tests/test_radial_projection.py` from an installed checkout.
