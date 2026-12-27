# Phase, contact and work in a driven D–D pair

[`cf.dynamics`](../src/cf/dynamics.py) follows the relative vibration of **one**
pair through two pulses and a period of free relaxation. The calculation asks
how much interference survives in the probability of finding the nuclei
together, integrated over the entire observation window. Both nuclei can move
in phase through a large distance without changing their separation at all.
Only motion of the relative coordinate enters this calculation.

The [crystal scan](../src/cf/study.py) uses the nearest D–D shell for the
driven calculation. The equilibrium tables separately sum shells within a
cutoff. Neither calculation adds amplitudes from different pairs. The model
has no collective lattice phase, shared-site dynamics or coherent addition
of nuclear products from different sites. The
[2025 beam benchmark](beam.md) involves a different physical system.

## A phase comparison

In the [reference scan](../results/reference/driven.csv), the largest gain
occurs for the PdD075 model with 2% compression, a 0.20 Å screening length
and a 300 K bath. Comparing just the four phases at these assumed parameters
shows why three different ratios matter.

| Second pulse phase | Events / thermal events | Events / diagonal events | Input per pair (meV) | log₁₀ gain |
| ---: | ---: | ---: | ---: | ---: |
| 0°   | 1.5026 | 1.00014 | 2.528 | −79.148 |
| 90°  | 1.4990 | 1.00023 | 2.075 | −79.063 |
| 180° | 1.4943 | 1.00029 | 1.618 | −78.957 |
| 270° | 1.4977 | 1.00019 | 2.054 | −79.059 |

At 180°, nearly all of the roughly 49% increase over thermal equilibrium
survives if we omit interference terms when evaluating contact. Including
them adds about 0.029% to that diagonal estimate. This phase has the
**fewest expected events** of the four but costs less work, giving it the
largest output per unit input. Its expected count is only $4.90\times10^{-89}$
per pair in 1.117 ps. Across all 360 reference rows the integrated
interference factor ranges from 0.9859 to 1.0313. These values describe
the chosen potential, drive and bath. The scan does not establish that a
particular crystal realizes those conditions.

## State, force and phase

Use the lowest $N$ [radial eigenstates](pair.md) with $H_0=\mathrm{diag}(E_n)$.
Start with a Gibbs density matrix in that basis, or the ground state at zero
temperature. Define $X_{mn}=\int u_m(r)\,r\,u_n(r)\,dr$. The driven Hamiltonian
is $H_0-F(t)X_1$, where $X_1$ keeps only the two adjacent off-diagonals of
$X$. The reported mean separation uses the full projected $X$. Truncating
the drive omits level-dependent diagonal shifts and direct transitions
between more distant levels. The signed matrix elements matter because the
radial eigenfunctions have a fixed positive slope at the origin.

Let $\Delta=E_1-E_0$, $\omega=(1+\delta)\Delta/\hbar$ and
$z=\omega t/(2\pi)$. The fractional detuning is $\delta$. With $C$ cycles
per pulse, $G$ gap cycles and $R$ ringdown cycles, set
$h(z)=\sin^2(\pi z/C)$ for $0<z<C$ and zero elsewhere. The force in eV/Å is

$$
F(t)=\frac{g\Delta}{|X_{01}|}
\left[h(z)\cos(2\pi z)+h(z-C-G)\cos(2\pi z+\phi)\right].
$$

The input `phase_deg` sets $\phi$ in degrees relative to a continuously
running carrier. Changing it changes the force waveform and the work. The
dimensionless `coupling` $g$ sets the envelope scale. This postulated force
acts directly on the stretch. A spatially uniform force acting equally on
the two deuterons would drive their center of mass. The model supplies no
actuator, conversion from electric field to stretch force or mechanism for
selectively addressing all pairs.

The reference drive uses $g=0.04$, $\delta=0$, $C=3$, $G=1$ and $R=3$.
The ten-cycle window has duration $T_w=2\pi(2C+G+R)/\omega$. Different
mode frequencies therefore lead to different observation times.

## Environment and propagation

For adjacent levels $j-1,j$ with $j\ge1$, let
$b_j=[\exp((E_j-E_{j-1})/k_BT)-1]^{-1}$, setting $b_j=0$ at zero temperature.
Separate downward and upward jump channels have rates

$$
W_{j-1,j}=j(1+b_j)/\tau_r,\qquad W_{j,j-1}=j b_j/\tau_r.
$$

The second index is the source. Their ratio gives detailed balance for
each actual level spacing. Set $\Gamma_j=\sum_i W_{ij}$. Over an unforced
interval $s$ the populations evolve by
$\exp[(W-\mathrm{diag}(\Gamma))s]$. Each off-diagonal element $\rho_{mn}$
is multiplied by

$$
\exp\left[-i(E_m-E_n)s/\hbar
-\left(\frac{\Gamma_m+\Gamma_n}{2}
+\frac{(m-n)^2}{\tau_\phi}\right)s\right].
$$

The reference relaxation and pure dephasing scales are 1000 and 500 fs.
Both are assumptions. The total coherence lifetime also depends on the
levels and temperature. The environment acts even without an observer.
The bath has no memory, stays at fixed temperature and uses the same
undriven transition rates during the pulses. It excludes drive-dependent
dissipation, correlated jumps and feedback from heating.

Each step of duration $\Delta t$ applies this free and bath evolution for
half a step, then $\rho\mapsto U\rho U^\dagger$ with
$U=\exp[iF(t+\Delta t/2)X_1\Delta t/\hbar]$, then a second half step.
A degree-16 Taylor recurrence exploits the tridiagonal generator. Steps
with $2|F|\Delta t\max_j|X_{j,j+1}|/\hbar>0.5$ are rejected. Increase
`steps_per_cycle` if this happens. In `Trace`, index $i>0$ of `force_ev_a`
stores the midpoint force for the step ending at `times_fs[i]`. The initial
entry is a zero placeholder.

## Separating population transfer from contact interference

Let $a_n=\sqrt{\lambda_n}$ for the stationary per-pair rates from
[`cf.pair`](pair.md). We assume a single coherent contact channel for the
readout, allowing all amplitudes at the origin to interfere. Distinguishable
final states or averaging over phase could reduce those terms. Define

$$
r(t)=a^\dagger\rho(t)a,\qquad
r_d(t)=\sum_n \lambda_n\rho_{nn}(t),\qquad
B=\int_0^{T_w} r(t)\,dt,\quad B_d=\int_0^{T_w}r_d(t)\,dt.
$$

The integrals use seconds and trapezoidal weights combined in log space.
Fusion is a rare-event diagnostic with no depletion or back reaction.

- `interference_factor` is $B/B_d$. The diagonal control uses the same
  populations at each time. It retains any effect of coherence on population
  transfer. It cannot substitute for a second evolution with stronger dephasing.
- `log10_rate_boost` in the scan is $\log_{10}[B/(T_w r_{\rm thermal})]$.
  This includes both excitation and interference. The thermal rate uses the
  same pair, basis and bath temperature.
- For a normalized positive density matrix, $r\le N r_d$ by Cauchy–Schwarz,
  and $r\le \sum_n\lambda_n$ by the sole nonzero eigenvalue of $aa^\dagger$.
  The latter gives the reported subspace bound after multiplication by
  duration and conversion to gain. It holds for that basis, time and input
  budget only. It assumes no cost for holding an optimal state and can change
  sharply as levels are added.

## Energy accounting

Each kick contributes $w_i=\mathrm{Tr}[H_0(\rho_{\rm after}-\rho_{\rm before})]$.
Each free half step contributes the opposite change in bare energy to heat
delivered to the bath. Thus at every recorded time the net work equals the
change in mean bare energy plus cumulative heat. For the 180° row above,
1.531 meV of net work splits into 0.738 meV left in the pair and 0.792 meV
released to the bath, within rounding.

The input budget credits no recovery from negative kicks. With drive
efficiency $\eta$ and overhead $E_{\rm aux}$ per pair per window, it uses

$$
E_{\rm in}=\frac{\sum_i\max(0,w_i)}{\eta}+E_{\rm aux},\qquad
Q=\frac{(3.65\times10^6\,\mathrm{eV})B}{E_{\rm in}}.
$$

The numerator uses the mean primary energy of the two equally weighted
[branches](beam.md), including energy carried away by neutrons. The reference
budget assumes unit efficiency and zero overhead. It omits sample preparation,
maintenance of strain and temperature, energy lost in other modes, reset and
power conversion. Summing positive changes in the bare energy is a model for
work delivered to the pair. It cannot predict a device's electrical demand.
A finite ringdown need not restore equilibrium for another identical cycle.

`log10_gain` reports $\log_{10}Q$ and is undefined (`None`) for zero cost.
The numerator includes the equilibrium background. A comparison of energy
attributable to forcing alone would replace $B$ with $B-T_w r_{\rm thermal}$.
As the drive tends to zero, dividing background output by vanishing work
can make gross gain misleading. No ratio here establishes net electricity.

## Checks before interpreting a result

Run `python -m pytest tests/test_dynamics.py` for detailed balance, equilibrium,
the isolated limit, kick accuracy, density matrix and work checks, and a
second-order time refinement test. Repeat a candidate with twice the steps
per cycle, a larger basis and a finer radial mesh separately. Check the
integrated event counts, positive work and gain, since a small energy balance
error alone cannot establish accuracy. The largest fraction of diagonal
contact from the top $\max(2,\lfloor N/8\rfloor)$ states is reported as
`max_edge_contact_fraction`. A large fraction warns of missing states.
A small value cannot certify convergence of coherent terms. Extreme rate
ranges or near cancellation can lose precision even with scaled amplitudes.
Treat a nonpositive contact error as a failed calculation.

### Reading the background subtraction

The scan and trace use `increment_sign` and `log10_abs_incremental_gain`
to store the sign and log magnitude of $Q_{\rm inc}=Q(1-T_w r_{\rm thermal}/B)$.
The subtraction uses a difference of exponentials in log space. When the
difference is exactly zero the sign is zero and the logarithm is empty.
At zero input cost both gain ratios are undefined. Very weak pulses can
give a difference smaller than the numerical error in either term.
The two trajectories compared for this subtraction share the same duration.
