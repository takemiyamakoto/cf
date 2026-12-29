# High-precision radial matching

The [analytic routine](../src/cf/radial_precision.py) computes the change in norm and free Hamiltonian when the open channels are continued from an inner Gaussian basis to an outer polynomial basis. The two bases meet at radius $s$, and the scattering surface is at $R=40$ fm. Only direct relative-motion terms are changed. The [four-body calculation](../src/cf/expanded.py) supplies exchange, nuclear interactions and coupling to the [closed channels](continuum.md).

The routine uses a local mpmath context with 50 decimal digits, plus guard digits for the outer integrals. It treats the supplied binary64 widths, charges, kinetic constants and radii as the input data. It rounds the completed corrections to binary64. The change of precision is confined to this part of the calculation. Errors in the input matrices and finite basis remain. [Linear solve refinement](precision.md) addresses a separate source of numerical error.

## Gaussian tails

For the physical relative coordinate $r$ and precision $a$ in fm⁻², the normalized reduced radial function is

$$
g_a(r)=c_a r^{\ell+1}e^{-ar^2/2}, \qquad
c_a=\sqrt{\frac{2a^{\ell+3/2}}{\Gamma(\ell+3/2)}}.
$$

Here $\ell=0$ for the incident pair and $\ell=J$ for the outgoing products in sectors $J=0,2$. These are the relative Gaussian conventions of the [cluster products](spinors.md). For each pair of widths $a,b$, set $z=(a+b)/2$ and

$$
T_m=\int_s^\infty r^m e^{-zr^2}dr.
$$

When $zs^2$ is large, subtracting the integral on $[0,s]$ from the full integral can lose all useful digits. We evaluate the tail directly by the complementary error function and upward integration by parts,

$$
T_0=\frac{\sqrt{\pi}}{2\sqrt z}\operatorname{erfc}(s\sqrt z), \qquad
T_1=\frac{e^{-zs^2}}{2z}, \qquad
T_{m+2}=\frac{(m+1)T_m+s^{m+1}e^{-zs^2}}{2z}.
$$

The norm, kinetic form including centrifugal energy, and Coulomb integral removed from the open Gaussian block are respectively

$$
\begin{aligned}
M_{ab}&=c_a c_b T_{2\ell+2},\\
K_{ab}&=c_a c_b\left[(\ell+1)(2\ell+1)T_{2\ell}
 -(\ell+1)(a+b)T_{2\ell+2}+abT_{2\ell+4}\right],\\
V_{ab}&=c_a c_b T_{2\ell+1}.
\end{aligned}
$$

The free-energy combination is $\kappa K+q V$ with the [same kinetic and Coulomb coefficients](../src/cf/four_body.py) as the direct kernels. The threshold contribution to the change in energy is added by `direct_match` using the change in norm.

## Continuous outer element

Write $d=R-s$, $u=(R+s)/d$ and $r=(d/2)(u+x)$ with $-1\le x\le1$. The outer continuation of $g_a$ is $g_a(s)B_0(x)$, where $B_0=(1-x)/2$. Each extra polynomial $B_i=P_i+P_{i-1}$ for $i\ge1$ vanishes at the join and equals 2 at the surface. The $P_i$ are Legendre polynomials. Thus the value at the join is continuous, and only the added polynomials have boundary sources.

For the mass form, $\int_s^R P_i P_j dr=d\delta_{ij}/(2i+1)$. The derivative form follows from $dB_i/dx=\sum_{k=0}^{i-1}(2k+1)P_k$ for $i\ge1$. The integral $\int_s^R B_i'(r)B_j'(r)dr$ equals $4\min(i,j)^2/d$ when both indices are positive, $-2/d$ when only one is positive and $1/d$ when both are zero.

For the remaining two forms, define $Q_i(u)=\tfrac12\int_{-1}^1 P_i(y)/(u-y)\,dy$. For $i\ge j$,

$$
A_{ij}=\int_s^R \frac{P_i(x)P_j(x)}r\,dr
 =2(-1)^{i+j}P_j(u)Q_i(u), \qquad
\int_s^R \frac{P_i(x)P_j(x)}{r^2}\,dr
 =-\frac2d\frac{\partial A_{ij}}{\partial u}.
$$

To obtain the first identity substitute $y=-x$. The quotient of $P_j(y)-P_j(u)$ by $u-y$ is a polynomial of degree below $i$ and integrates to zero against $P_i(y)$. Differentiating the same integral at fixed $d$ gives the second identity. The code applies the change from $P$ to $B$ to both indices.

Both Legendre functions use the three-term recurrence with $P_0=1$, $P_1=u$, $Q_0=\tfrac12\log(R/s)$ and $Q_1=uQ_0-1$. The derivatives are propagated alongside them. Forward propagation can contaminate the decreasing solution $Q_i$ with the increasing solution $P_i$. At large order the recurrence has growth factors $u\pm\sqrt{u^2-1}$. For maximum degree $n$ the implementation budgets an additional $10+\lceil2(n+1)\log_{10}(u+\sqrt{u^2-1})\rceil$ decimal digits. This is a numerical safeguard. It does not certify the error in the scattering matrix.

## Checking the calculation

From an [installed checkout](../README.md#run-it), run

```sh
python -m pytest -q tests/test_radial_precision.py tests/test_expanded.py
```

The [precision tests](../tests/test_radial_precision.py) independently integrate the added element by Gauss–Legendre quadrature and the removed tails by Gauss–Laguerre quadrature with $t=z(r^2-s^2)$, using 55 decimal digits. They include Gaussian norm corrections below $10^{-50}$, a narrow outer interval of 0.25 fm, and free neutral S and D waves with known surface logarithmic derivatives. The [matching tests](../tests/test_expanded.py) also check tail formulas against incomplete gamma functions and test the dependence on the join radius.

Geometry is cached by widths, split radius, surface radius and polynomial count. The completed matrices are cached per channel and orbital angular momentum. Each call returns copies so a matrix assembly can change them without affecting later calls.
