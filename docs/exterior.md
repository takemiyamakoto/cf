# Matching a nuclear boundary to a crystal

A nuclear reaction calculation can provide a complex radial logarithmic derivative $L=u'(R)/u(R)$ at a radius $R$ where only the Coulomb and crystal potentials matter outside the surface. Primes at this surface denote derivatives in fm. The [exterior solver](../src/cf/exterior.py) transports two independent radial solutions from $R$ to a resolved point in the crystal. The same transport applies to every nuclear model supplying $L$ at that radius.

## Transfer and current

For a given real vibrational energy $E_n$, choose $M_n$ as the last mesh point on the forbidden side of the innermost turning point. Use the positive [normalized reduced radial wave](pair.md) at that point, with $\int |u_n|^2\,dr=1$ in Å. The [crystal potential](inner_replay.md) includes the mutual point-charge repulsion exactly once. In the interval $R\le r\le M_n$, solve

$$
u''(r) = \frac{V(r)-E_n}{C} u(r),\qquad
C=\frac{\hbar^2}{2\mu},\qquad \mu=m_d/2.
$$

Use initial data $(1,0)$ for the first column, $(0,1)$ for the second. Their values $P_n,Q_n$ at the matching point give

$$
u_n(M_n)=P_n u_n(R)+Q_n u'_n(R)
        =\left(P_n+Q_n L_n\right) u_n(R).
$$

$P_n$ is dimensionless and $Q_n$ in fm. The exterior operator is real, so radial probability current is conserved along the interval. For an absorptive surface $L_n=\alpha_n-i\beta_n$ with $\beta_n\ge0$, the inward current is $-(\hbar/\mu)\operatorname{Im}(u^*u')$. An exit channel with partial loss $0\le\beta_{nc}\le\beta_n$ receives

$$
\lambda_{nc}=\frac{\hbar}{\mu}\frac{|u_n(M_n)|^2\beta_{nc}}{|P_n+Q_n L_n|^2}.
$$

The denominator always uses the **total** boundary derivative. Rates add for orthogonal final states. The radial current already integrates over solid angle, and the exterior solution accounts for barrier penetration. Neither an extra $4\pi$ nor a second Gamow factor belongs in this expression. To convert the result to inverse seconds multiply $\hbar/\mu$ in m²/s by $10^{25}$ for a density in Å⁻¹ and a loss derivative in fm⁻¹. A vanishing partial loss gives zero flux, represented by a logarithm of minus infinity.

This is a weak-loss calculation. It holds the normalized outer crystal amplitude, real eigenenergy and drive dynamics fixed. The previous reference Hamiltonian supplies those states. The transfer reads neither a contact density nor a reaction rate from that reference. A large nuclear shift of the vibrational eigenstates, a strong resonance or appreciable depletion could invalidate this matching approximation.

## A conditional check independent of nuclear input

For a forbidden interval, both columns are positive at $M_n$. If the real derivative obeys $\alpha_n\ge0$, then

$$
(P_n+Q_n\alpha_n)^2+(Q_n\beta_n)^2
\ge P_n^2+(Q_n\beta_n)^2 \ge 2P_n Q_n\beta_n.
$$

Consequently the **total** rate of state $n$ satisfies

$$
\lambda_n \le \frac{\hbar}{\mu}\frac{|u_n(M_n)|^2}{2P_n Q_n}.
$$

The maximum occurs at $\alpha_n=0$ and $\beta_n=P_n/Q_n$. Sending the absorption strength to infinity suppresses transmission by reflection. This maximum allows an independent optimal derivative at each energy. It does not require a scattering length, nuclear force or branching fraction. Within a finite set of levels the sum of these maxima bounds the instantaneous conditional rate for any normalized density matrix and any positive rate operator with the stated diagonal bounds. This follows because each eigenvalue of the rate operator is at most its trace.

Passivity alone only restricts the imaginary part. A negative real derivative near $-P_n/Q_n$ can yield resonant enhancement and evade the inequality. The bound depends on $R$, the assumed class of surface derivatives, the retained levels and the fixed outer normalization. It cannot exclude every nuclear Hamiltonian or crystal.

## Numerical checks

The code uses $t=\ln(r/R)$ and $v=e^{-t/2}u$. In the transformed equation $v''=f v$, the coefficient is $f=1/4+r^2(V-E_n)/C$, with $r$ in Å in the coefficient. Initial transformed slopes are $-1/2$ and $R$ in fm for the two columns. A fourth-order Runge–Kutta step obtains their next values. The [logarithmic Numerov procedure](pair.md#numerics) then accumulates each column through a sum of log pivots. Since the second column starts at zero, its first nontrivial ratio begins one step later. Only logarithms of $P_n,Q_n$ and $|u_n(M_n)|$ are retained.

The [tests](../tests/test_exterior.py) compare both columns with the analytic zero-energy repulsive Coulomb solutions $\sqrt{r/b}\,I_1(2\sqrt{br})$ and $2\sqrt{br}\,K_1(2\sqrt{br})$, where $b$ is the Coulomb coefficient divided by $C$ in consistent units. They independently transport a complex boundary derivative between 10 and 35 fm in cubic TiD₂ with an adaptive Runge–Kutta integrator, then compare rates at both surfaces. They also test saturation of the conditional bound, its failure outside the allowed class, flux addition, and the SI conversion. Run `python -m pytest -q tests/test_exterior.py` from the repository root.
