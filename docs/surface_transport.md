# Moving the exterior Coulomb surface

The [surface solver](../src/cf/surface_transport.py) moves the boundary of a **fixed** microscopic calculation through a region of uncoupled Coulomb and centrifugal motion. It propagates the energy dependence as well as the surface normalization. This allows crystal calculations to use a common 40 fm surface.

Two different radii enter convergence checks.

- The **inner join** is where the microscopic model replaces exchange, rearrangement and finite-size effects by independent point-Coulomb waves. Moving this join requires another microscopic calculation. Dependence on that choice can reflect missing tails or an inadequate radial basis. The [interior free-wave check](free_join.md) isolates one source of this error.
- The **exterior surface** is where one evaluates the solution in the uncoupled region. Transport between two such surfaces preserves the observable reaction flux after correcting its normalization. A successful transport test alone leaves the inner join untested.

All input energies and releases are in MeV and radii in fm. Each calculation uses the [existing masses and charges](../src/cf/four_body.py). The entrance has orbital angular momentum zero. The proton–triton and neutron–helium-3 products have $\ell=J$. Both exit spin couplings at $J=2$ use the same pair of radial equations.

## Propagating the surface solution

Write $p=\kappa u'$ for a reduced radial wavefunction $u$ in one channel with $\kappa=\hbar^2/(2\mu)$. With $b$ the Coulomb coefficient divided by $\kappa$ and $k^2=(E+Q)/\kappa$, the radial equation is

$$
u''=\left[\frac{\ell(\ell+1)}{r^2}+\frac{b}{r}-k^2\right]u.
$$

The entrance has $Q=0$. The equation remains regular at $E=0$ for every positive $r$. The transfer matrix $T$ takes $(u,p)$ at $r_a$ to $(u,p)$ at $r_b$. Its determinant is one by Wronskian conservation.

For a step from $r_0$ to $r_0+h$, use $x=(r-r_0)/h$, $v=h/r_0$, $M=k^2h^2$ and $B=b h v$. Multiply the radial equation by $(1+vx)^2$ and expand $u=\sum_n u_n x^n$. Starting with $u_0=u(r_0)$ and $u_1=hp(r_0)/\kappa$, the coefficients obey

$$
\begin{aligned}
(n+1)(n+2)u_{n+2}={}&-2vn(n+1)u_{n+1}\\
 &+\left[(\ell(\ell+1)-n(n-1))v^2+B-M\right]u_n\\
 &+v(B-2M)u_{n-1}-v^2 M u_{n-2}.
\end{aligned}
$$

Negative subscripts contribute zero. The implementation limits $|v|$ to $1/4$ and $|kh|$ to 2, steps in either direction and requires six consecutive small contributions. It starts the two columns with unit value and unit flux coordinate, respectively. A separate pointwise solve checks the transfer determinant and symmetry of the propagated boundary operator.

In matrix notation $T_{11},T_{12},T_{21},T_{22}$ are diagonal across channels. For the coupled boundary maps $p=Du$ and $u=Gp$, the respective transfers are

$$
D_b=(T_{21}+T_{22}D_a)(T_{11}+T_{12}D_a)^{-1},
\qquad
G_b=(T_{11}G_a+T_{12})(T_{21}G_a+T_{22})^{-1}.
$$

The [archived expansion](expanded.md#solver-and-energy-dependence) gives $G_a$ in powers of $z=(E-E_*)/\Delta$ about $E_*=40$ eV with $\Delta=60$ eV. To transfer each coefficient use $M=M_*+h^2\Delta z/\kappa$ in the recurrence. At each order only the preceding energy order supplies an extra source. For $P=T_{11}G_a+T_{12}$ and $W=T_{21}G_a+T_{22}$ the coefficients satisfy

$$
(G_b)_n=\left(P_n-\sum_{j=0}^{n-1}(G_b)_j W_{n-j}\right)W_0^{-1}.
$$

The transfer of the real Taylor coefficients uses local Decimal arithmetic for the radial powers and mpmath for the small coupled matrices. The independent pointwise transfer uses mpmath throughout, carrying two real solutions in the real and imaginary components of a single recurrence. Both default to 50 decimal digits plus 16 guard digits. The returned [response](../src/cf/shifted.py) stores the completed matrices in binary64 for the crystal replay. Precision in the exterior calculation cannot recover digits missing from the microscopic input.

## Independent outgoing match

For each product take the outgoing wave proportional to
$e^{ikr}(-2ikr)^{\ell+1} U(a,2\ell+2,-2ikr)$, with $a=\ell+1+i b/(2k)$ and $U$ the Tricomi confluent hypergeometric function. Its logarithmic derivative at $r$ is

$$
L=ik+\frac{\ell+1-a R}{r},\qquad
R=\frac{y\,U(a+1,2\ell+3,y)}{U(a,2\ell+2,y)},\qquad y=-2ikr.
$$

For $c=a-2\ell-1$ write $F(a,c)=y^a U(a,1+a-c,y)$. The identities $F(a,c)=F(c,a)$ and
$F(a+1,c)=F(a,c)-(c/y)F(a+1,c+1)$ give a continued fraction for $R=F(a+1,c)/F(a,c)$. Its partial denominators are all 1 and its successive numerators are $c/y,(a+1)/y,(c+1)/y,(a+2)/y,\ldots$ in the denominator of the initial reciprocal. For the neutral channel $c=-\ell$ terminates the fraction. We compare successive convergents for charged channels and check for positive outgoing flux.

Solve the [coupled product equations](coupled.md) using these slopes, with the entrance surface amplitude fixed at one. Let $L_b$ be the resulting entrance logarithmic derivative and $\beta_{i,b}$ the outgoing partial currents. To compare with unit entrance amplitude at $r_a$, use the entrance transfer alone,

$$
v_a=T_{22}-T_{12}\kappa L_b,\qquad
L_a=\frac{T_{11}\kappa L_b-T_{21}}{\kappa v_a},
\qquad \beta_{i,a}=\frac{\beta_{i,b}}{|v_a|^2}.
$$

The sum of the partial currents must equal $-\mathrm{Im}\,L$ at each surface in its own normalization. The mapped partial currents and complex entrance slope must agree separately.

## Checks and use

`check` transports the derivative at each specified energy, evaluates the outgoing conditions again and compares the renormalized flux. `relocation_check` evaluates the rounded Taylor series at its new surface and checks it against the original response. The latter comparison also measures finite Taylor order and archival rounding effects. Near a surface pole, the local series may be inadequate even if the pointwise propagation is accurate. A finite sample cannot rule out all intervening poles.

```python
from cf import coupled, surface_transport as st

for response in coupled.load("results/integrals/expanded/scattering/primary.npz"):
    moved = st.relocate(response, stop=48.0)
    print(st.relocation_check(response, moved))
    print(st.check(response, 40e-6, radii=(44, 48, 52)))
```

The [tests](../tests/test_surface_transport.py) compare the two independent zero-energy entrance solutions to modified Bessel functions, propagate regular Coulomb functions, verify the outgoing slopes with regular and irregular Coulomb functions, and compare the high-precision currents to the earlier radial solver. A reverse transfer is a mathematical consistency check. The assumption of pure Coulomb motion must be justified separately for each physical application.
