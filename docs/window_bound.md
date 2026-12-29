# Finite observation windows and arbitrary interior interactions

The [finite-radius current calculation](exterior.md) has a conditional maximum that requires a nonnegative real logarithmic derivative at the nuclear surface. A resonance can violate that condition. This [separate check](../src/cf/window_bound.py) asks a different question. If the initial state occupies the retained crystal levels, how much probability can reach an orthogonal product record by the end of the drive, even if the nuclear interaction inside 50 fm supports a resonance?

There is a finite-time inequality for this question. The [numerical table](../results/nuclear/window_bound.csv) evaluates it with the simulator's estimates of continuum wavefunctions. The inequality is conditional on the model below. The numerical values have no certified error bars for the wavefunction tails.

## Scope of the comparison

- The reference entrance channel has reduced radial Hamiltonian $H_0=-C\,d^2/dr^2+V(r)$, with $C=\hbar^2/(2\mu)$ in eV Å². It uses the regular origin condition and the same [crystal potential](inner_replay.md) as the corresponding simulation. Its initial state is any normalized superposition or mixture in the span of the first $m$ exact reference eigenstates. This is a preparation assumption. There is no initial nuclear product or separately populated interior level.
- For the comparison, allow any self-adjoint Hamiltonian $H$ on an enlarged space including products, provided it agrees with $H_0$ on cut-off entrance waves that vanish for $r\le R$. More precisely, the cut-off waves used below must lie in the domain of $H$ and $H\chi\psi=H_0\chi\psi$ there, with the result entirely in the entrance channel. This permits arbitrary couplings confined inside $R=50$ fm. It excludes any interior interaction that acts directly on entrance waves outside that radius. It also excludes nonlocal changes to the crystal potential or bath.
- Use the same [split time schedule](dynamics.md) in both evolutions. Between successive free intervals apply identical isometries for kicks and bath updates, extending the reference operations to the larger Hilbert space. Retain auxiliary states as needed to represent the bath or purify a mixed state. These updates keep the reference in its retained subspace and leave it without products. They may not introduce a new reference transition to a nuclear channel. This assumes the exact unitary kicks and exact dissipative maps represented by the integrator. Floating-point approximations are outside the theorem.
- At the end measure the probability of a product or a reaction record orthogonal to the entire reference entrance state. An irreversible product flag, if used, must be included in the enlarged unitary evolution. Credit at most one event per pair, at most 4.1 MeV, with no spin suppression. Retain the positive work from the corresponding archived run as the comparison budget. There is no guarantee that a different Hamiltonian would require the same work. This test concerns the energy return at that **fixed budget**.

## Cutting out the unknown interior

Let $X=300$ fm and $0<2R<X$. For each reference level $n$, take the normalized reduced radial function $u_n$ in Å⁻¹ᐟ², with positive slope at the origin. All radii in the formulas below use Å. Set

$$
A=\left(\sum_{n=1}^{m}|u_n(X)|^2\right)^{1/2}.
$$

On $[0,X]$ the potential exceeds every retained energy. The computation checks this using $C_{\rm Coul}/X$ plus the smallest finite energy among the cubic knots, endpoints and stationary points. Thus $u_n''=(V-E_n)u_n/C$ is positive once $u_n$ is positive. Each regular solution is increasing and convex. A secant from the origin bounds its value, and a secant to $X$ bounds its derivative. For $0\le r\le2R$,

$$
0\le u_n(r)\le\frac{2R}{X}u_n(X),\qquad
0\le u_n'(r)\le\frac{u_n(X)}{X-2R}.
$$

Apply Cauchy–Schwarz to any normalized reference superposition $\psi$ with possibly vector-valued coefficients for a bath or auxiliary space. The same upper bounds apply in norm with $A$ in place of $u_n(X)$. Denote these amplitude and derivative limits by $U=2RA/X$ and $D=A/(X-2R)$.

Choose $\chi=0$ below $R$, $\chi=1$ above $2R$, and $\chi=3z^2-2z^3$ in between, with $z=(r-R)/R$. Its first derivative is continuous and its two derivative bounds are $3/(2R)$ and $6/R^2$. The discarded norm is bounded by $B$ and the Schrödinger residual of the cut-off reference evolution by $J$,

$$
\begin{aligned}
\|(1-\chi)\psi\|&\le B=\sqrt{2R}\,U,\\
\|(H\chi-\chi H_0)\psi\|
  &=C\|\chi''\psi+2\chi'\psi'\|\\
  &\le J=C\sqrt R\,\left(\frac{6U}{R^2}+\frac{3D}{R}\right).
\end{aligned}
$$

The commutator vanishes outside the transition region. The derivation requires no estimate of the strength of the nuclear interaction.

## From a norm to a probability

Write $U_0(t)$ and $U_H(t)$ for the two free evolutions. Differentiating $U_H(t-s)\chi U_0(s)\psi$ in $s$ and integrating from zero to $t$ bounds $\|U_H(t)\chi\psi-\chi U_0(t)\psi\|$ by $tJ/\hbar$. Removing the cutoffs at the two ends adds at most $2B$. Both endpoints of the **reference** evolution are in the retained subspace.

Telescope the difference of the two complete evolutions one free interval at a time. For each term, the preceding operations are the reference evolution, so its input remains in that subspace. The following operations preserve the norm, even if the interacting evolution visits states outside it. Bath and kick operations are common and introduce no additional difference terms. For $N$ intervals of total duration $T$, the final state difference is bounded by $2NB+TJ/\hbar$. Because the reference state has zero projection on the product record, its squared norm bound gives

$$
p_{\rm product}(T)\le\min\left\{1,\left(2NB+TJ/\hbar\right)^2\right\},\qquad
Q_{\rm window}\le\frac{4.1\times10^6\ \mathrm{eV}}{W_+}\,p_{\rm bound}.
$$

Each of the ten cycles uses the archived steps per cycle, with two free half steps per step. The code uses $N=20\,n_{\rm steps}$ and the actual duration in fs with $\hbar$ in eV fs. An unlimited number of intervals, an arbitrarily long wait, or an incoming beam is outside this comparison. No stationary reaction rate, nuclear branching ratio or contact coefficient enters.

## Evaluating the inequality

The solver regenerates each reference [radial spectrum](pair.md) and reads $u_n(X)$ from the normalized matched tail. $X$ is the first interior mesh sample on the 0.003 Å grid and the second on the 0.0015 Å grid. Both use the same physical cutoff and sample radii. The reference regular solution is only a comparison state. Its tiny amplitudes require the logarithmic inner integration. The theorem uses exact continuum eigenstates and exact subspace-preserving operations. This calculation substitutes numerical estimates of those inputs. In particular, a small absolute eigenvector residual cannot by itself certify an exponentially small tail.

| Runs | Largest estimated conditional gain ceiling |
| --- | ---: |
| 156 direct, finest available outer grid per pair and strain | 7.87 × 10⁻⁵³ |
| 180 direct, including coarser outer grids | 2.65 × 10⁻⁵¹ |
| 720 runs with 40 levels across all variants | 6.27 × 10⁻⁵¹ |
| 40 selected refinements with 64 levels | 1.41 × 10⁻⁴⁴ |

The 64-level result allows occupation of 24 additional higher-energy states, so its larger ceiling cannot be interpreted as an error bar on the 40-level rate. The estimates concern the retained initial subspace and the specified drive and bath schedule. They give no unrestricted limit on the performance of a real material.

After [installation](../README.md#run-it), use the following commands to rebuild the table offline. The `dataset` and one-based `row_id` columns refer to data rows in [driven.csv](../results/nuclear/driven.csv) and [refinement.csv](../results/nuclear/refinement.csv). The latter input is optional when processing a run without refinements.

```sh
python -m cf.window_bound --source results/nuclear --out run/nuclear --jobs 2
python -m pytest -q tests/test_window_bound.py
```
