# Quantum contact model for a bound D–D pair

This module asks how much short-range probability remains when crystal geometry and an assumed restoring force constrain the relative motion of two deuterons. It can test how strongly the answer depends on a choice of electronic screening. It does not estimate the screening of a given material from its crystal structure.

## What is being approximated?

For every selected pair, retain only the magnitude $r$ of its relative coordinate. A uniform translation of both nuclei therefore does nothing. The kinetic energy uses the reduced mass $\mu=m_d/2$. Treat the occupied shell as spherically symmetric and keep just the $s$ wave. The real crystal breaks rotational symmetry, and this approximation loses all directional couplings, transverse vibrations and angular barriers.

Represent the relative vibration by the energy quantum $q=\hbar\omega$ in eV, using the supplied mode energy divided by 1000. This choice follows from two independent equal-frequency harmonic sites. Their relative mode has the same frequency, with half their mass. Actual phonons have eigenvectors, dispersion and correlations. Interpreting a single vibrational energy as the pair quantum is a model assumption.

Let $d$ be the shell separation in Å, $C=\hbar^2/(2\mu)$ in eV Å² and $Y(r)=\alpha\hbar c\exp(-r/\ell)/r$. Use

$$
V(r)=\frac{q^2}{4C}(r-d)^2+
\begin{cases}
Y(r)-Y(d)-Y'(d)(r-d)-\tfrac12 Y''(d)(r-d)^2 & r<d,\\
0 & r\geq d.
\end{cases}
$$

The inner correction restores the point Coulomb singularity while preserving the measured or assumed minimum, slope and curvature. Simply adding a Yukawa potential to the oscillator would change its equilibrium and count the local core stiffness twice. The potential and its first two derivatives are continuous at $d$. The resulting extrapolation far from equilibrium is a **phenomenological choice**. Real bonding, charge rearrangement, defects, exchange, escape, hopping and lattice displacement can radically change it. The harmonic well confines even high-energy states that may be unbound in a real sample.

The static length $\ell$ in Å is a sensitivity parameter. A beam experiment's fitted enhancement energy cannot be inserted as a bound-state screening length without microscopic justification. A [related Yukawa and harmonic model](https://doi.org/10.1088/0954-3899/15/10/005) explores the sensitivity to both length scales. [Leggett and Baym](https://doi.org/10.1103/PhysRevLett.63.191) derive equilibrium constraints for interacting systems. The effective potential here does not enforce the experimental impurity affinities required by those constraints. A scan across arbitrary values of $\ell$ does not establish that any candidate physically realizes them.

## From the wavefunction to a conditional reaction rate

The returned array `psi[n,i]` stores the **reduced radial function** $u_n(r_i)$ with inner product $\int u_m^*u_n\,dr$. Its full spatial wavefunction is $u_n(r)/(\sqrt{4\pi}r)$. The radial boundary conditions are $u_n(0)=0$ and decay at large separation. The energy zero is $V(d)$. Each state has positive slope at the origin, so amplitudes have a consistent phase convention for coherent superpositions.

$$
-Cu_n''+Vu_n=E_nu_n,\qquad
P_n(0)=\frac{|u'_n(0)|^2}{4\pi},\qquad
\lambda_n=A P_n(0).
$$

Here $P_n(0)$ is a density in Å⁻³. It is the regular Coulomb wave extrapolated to the origin. It must never be replaced by the value at the first grid site. Short-range strong interactions are folded into the coefficient $A$. There is no second multiplication by a Gamow factor.

Following [Koonin and Nauenberg](https://doi.org/10.1038/339690a0) and their [preprint, Table 1](https://www.newenergytimes.com/v2/library/1989/1989KooninNauenberg.shtml), take the summed low-energy $S(0)=0.11$ MeV barn for the neutron and proton channels. The low-velocity Coulomb factor $2\pi\eta/(e^{2\pi\eta}-1)$, where $\eta=\alpha c/v$, divides out of $\sigma v$ to give

$$
A = \frac{S(0)}{\pi\alpha\mu c} \simeq 1.53\times10^{-16}\;\mathrm{cm^3/s}
=1.53\times10^8\;\mathrm{Å^3/s}.
$$

This is the zero-range convention. Koonin and Nauenberg used a small finite evaluation radius in their molecular calculation. No molecular rate is assumed as a calibration, and the present crystal potential is unrelated to their high-accuracy molecular potential. The short-range input is spin averaged, with no exotic reaction branches, resonance multipliers or stimulated final states. The result is a conditional per-pair hazard in s⁻¹. Site pairs may share nuclei and cannot necessarily all undergo independent coherent motion simultaneously.

In the ideal contact model, a coherent state with amplitudes $a_n$ would have instantaneous rate $|\sum_n a_n \sqrt{\lambda_n}|^2$. This is a maximum-interference approximation for indistinguishable nuclear outcomes. Phase averaging, release of distinguishable lattice excitations and different final-state energies can suppress the interference. The equilibrium function instead computes a diagonal Gibbs mixture with a log-sum-exp numerator and denominator.

## Numerics

1. Use a uniform radial grid with zero endpoints. The outer Dirichlet wall lies eight oscillator lengths beyond the classical outer turning point for an upper estimate of the last energy. Restricting the oscillator to the interval $[d,\infty)$ with a hard wall at $d$ gives that conservative energy estimate.
2. Initialize states from a three-point symmetric tridiagonal eigensystem. Refine by Rayleigh inverse iterations of the compact Numerov matrix $B^{-1}K+V$, with $K$ the three-point kinetic operator and $B=\mathrm{tridiag}(1,10,1)/12$. Left multiplication by $B$ keeps each solve tridiagonal. Verify residuals and level ordering.
3. The tiny inner amplitudes in an ordinary eigensolver are dominated by floating-point roundoff. For each eigenenergy independently solve the regular point-charge equation outward from $10^{-8}$ Å. This start is a mathematical extrapolation, not an interior nuclear model. The substitutions $t=\ln(r/\mathrm{Å})$ and $v(t)=u(r)/\sqrt{r}$ give $v''(t)=[1/4+r^2(V-E)/C]v(t)$. Start with the Coulomb cusp series $u(r)\sim r[1+\alpha\hbar c\,r/(2C)+\cdots]$.
4. For $v''=fv$, define $z_i=h^2 f_i/12$ and $w_i=(1-z_i)v_i$. The Numerov ratio recurrence is $p_i=(2+10z_i)/(1-z_i)-1/p_{i-1}$, where $p_i=w_{i+1}/w_i$. This is precisely the pivot sequence of a symmetric tridiagonal LDLᵀ factorization with off-diagonal entries of −1. Sum the log pivots, then convert to $\ln u$ and match at the last site just inside the inner turning point. The log mesh is refined with the uniform mesh. See [Johnson (1977)](https://doi.org/10.1063/1.435384) on renormalized Numerov methods.
5. Keep the eigenvector near its turning point. Replace the inner tail more than ten natural-log amplitude units below that match using four-point local interpolation of the regular solution in log coordinates, then renormalize. Even when part of the returned tail underflows, the rate stays in log space.

### What the numerical checks establish

Run `python -m pytest tests/test_pair.py`. The tests cover the half-line harmonic oscillator, a repulsive Coulomb plus harmonic confinement case with exact ground state $u\propto r(1+br)\exp(-b^2r^2/2)$, and the zero-energy point Coulomb solution $u=\sqrt{r/a}\,I_1(2\sqrt{ar})$ with $a=\alpha\hbar c/C$. The last test probes a dynamic range over 140 decades in amplitude using the exponentially scaled Bessel function. Verifying the numerical method does not validate the effective potential.

At illustrative inputs 2.75 Å, 40 meV and a 0.4 Å screening length, the 12-level, 300 K log₁₀ rate changes from −102.925555 to −102.925546 to −102.925545 as the mesh step halves from 0.004 to 0.002 to 0.001 Å. Thermal truncation has a much larger impact. The following values use a 0.002 Å mesh.

| States retained | log₁₀ rate at 300 K | log₁₀ rate at 600 K |
|---:|---:|---:|
| 4 | −104.658 | −103.827 |
| 12 | −102.926 | −99.663 |
| 24 | −102.828 | −97.643 |
| 48 | −102.828 | −97.305 |
| 64 | −102.828 | −97.305 |

To reproduce the truncation test after installing the package, run

```python
from cf.pair import solve, thermal_log10_rate

for count in (4, 12, 24, 48, 64):
    pair = solve(2.75, 40, 0.4, levels=count)
    print(count, *(thermal_log10_rate(pair, t) for t in (300, 600)))
```

Repeat both convergence checks at each condition of interest. Excited states with small populations can dominate the contact. A finite basis does not give an upper bound on the complete vibrational spectrum or on real material performance. A predicted response that depends on highly excited, chemically unstable states is outside the model's physical scope.
