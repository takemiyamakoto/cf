# Periodic screening from the local density of states

Given a spatially resolved low-energy electronic density of states, does
replacing it by its cell average change a long-wavelength screening estimate?
The answer within this model is yes. **Any inhomogeneity increases the
effective length at fixed mean density of states.** This is a property of
the chosen response model, with no general implication for nuclear tunnelling.

## The response being approximated

Let $D(\mathbf r)$ be the local density of states (LDOS) at the Fermi level
in states/(eV Å³), including spin, sampled on the full periodic cell. With
a smeared occupation $f$, this is the sum over states of $-f'(\epsilon)$
times their probability densities, with the appropriate Brillouin-zone
weights. The derivative is with respect to energy. Integrating $D$ over
the cell gives the states per eV per cell.

[Herbst and Levitt, Eqs. 47–49](https://arxiv.org/pdf/2009.01665#page=9)
derive a local approximation for the long-range part of the independent
particle response for use in self-consistent field preconditioning. We use
their local term as a static intraband model,
$\delta n(\mathbf r)\simeq-D(\mathbf r)\delta V(\mathbf r)$, where $V$ is
an electron potential energy. The screening diagnostic below is our
application of this approximation.

Consider a slowly varying source at a **nonzero** Bloch wave vector
$\mathbf q$ in a large crystal. Its average over the large crystal vanishes.
Write the response as a periodic envelope times $e^{i\mathbf q\cdot\mathbf r}$.
Combining the local response with the Coulomb kernel for the electron
potential energy gives the envelope equation

$$
\left[-(\nabla+i\mathbf q)^2+\kappa^2(\mathbf r)\right]u_{\mathbf q}=1,
\qquad
\kappa^2(\mathbf r)=4\pi C D(\mathbf r),\qquad
C=\frac{e^2}{4\pi\epsilon_0}\simeq 14.4\ \text{eV Å}.
$$

The right side is normalized to one. The screened interaction for this
source projected back onto its incident wave is $4\pi C\langle u_{\mathbf q}\rangle$,
where brackets denote a cell average. Using the thermodynamic limit first
and taking $\mathbf q\to0$ through nonzero values gives the periodic cell
problem solved here. The order of limits follows the distinction in
[section IV A](https://arxiv.org/pdf/2009.01665#page=6).

For a strictly uniform shift of potential at fixed total electron number,
the chemical potential shifts with it. The local approximation then includes
a global correction $D(\mathbf r)\langle D\,\delta V\rangle/\langle D\rangle$.
This cancels the density response to a constant shift. Our normalized source
in the limiting envelope equation does **not** describe such a perturbation.

## Length and bound

For $\mathbf q\to0$, write $L=-\nabla^2+\kappa^2$ and $u=L^{-1}1$. This
operator is positive definite on the periodic grid whenever $D$ is
nonnegative with positive mean. The Laplacian controls all nonconstant modes
and the positive mean penalizes the remaining constant mode. We report

$$
\ell_{\rm local}=\sqrt{\langle u\rangle},\qquad
\ell_{\rm uniform}=\frac{1}{\sqrt{4\pi C\langle D\rangle}}.
$$

This choice matches the zero-wave-vector limit of a model Yukawa kernel
$4\pi C/(q^2+\ell^{-2})$. Both lengths are in Å. For constant $D$, the
solution is exactly $u=1/\kappa^2$. For any accepted grid, use the
Cauchy–Schwarz inequality on $L^{1/2}1$ and $L^{-1/2}1$ in the normalized
cell inner product to get

$$
1\le\langle1,L1\rangle\langle1,L^{-1}1\rangle
 = \langle\kappa^2\rangle\ell_{\rm local}^2.
$$

Thus $\ell_{\rm local}\ge\ell_{\rm uniform}$, with equality for a uniform
field. The bound compares two calculations on the **same** input. It does
not bound a physical screening length obtained with a more complete theory.

## Numerical implementation

[The solver](../src/cf/localfield.py) accepts a 3D array of real, finite,
nonnegative values and a nonsingular 3 × 3 matrix $A$ of lattice vectors
as rows in Å. Index $(i,j,k)$ denotes fractional coordinates
$(i/N_1,j/N_2,k/N_3)$ with no repeated endpoints. The caller is responsible
for normalization, grid ordering and any treatment of negative values.
A zero mean would leave the source outside the range of the periodic
Laplacian, so the solver rejects that case.

For Fourier integer column $\mathbf m$ the Cartesian reciprocal vector is
$2\pi A^{-1}\mathbf m$. Its squared norm multiplies the coefficient of
$-\nabla^2$. On an even axis the samples cannot distinguish opposite
Nyquist signs. The collocation rule averages the squared norm over those
signs independently. Each Nyquist square survives while every mixed term
involving a Nyquist component vanishes. This preserves a real symmetric
operator on a skewed cell.

Preconditioned conjugate gradients use
$M=-\nabla^2+\langle\kappa^2\rangle$, inverted by real FFTs. Iteration starts
from the uniform solution. For the search direction
$p_{\rm new}=M^{-1}r+\beta p_{\rm old}$ we also update
$Mp_{\rm new}=r+\beta Mp_{\rm old}$. This costs one forward and one inverse
transform per iteration. The final residual is independently recomputed
with the Laplacian. Failure to attain the requested relative tolerance
raises an error.

| Report field | Meaning |
| --- | --- |
| **localfield_a**, **uniform_a** | Effective length and uniform reference in Å |
| **ratio_to_uniform** | Effective length divided by the uniform reference |
| **mean_ldos** | Mean states/(eV Å³) |
| **residual** | RMS of $Lu-1$, relative to the unit source |
| **mode_balance_error** | Absolute error in $\langle\kappa^2 u\rangle=1$ |
| **iterations** | Number of conjugate-gradient updates |

[Analytic tests](../tests/test_localfield.py) include a prescribed sinusoidal
solution, skewed cells, simultaneous Nyquist components, translation and
axis permutation. Scaling $A$ by $s$ and $D$ by $s^{-2}$ must multiply both
lengths by $s$. This is a dimensional check and supplies no law for how a
material's DOS changes under strain.

## Physical limits

The cell problem mixes Fourier components via a **local** coefficient.
It omits the nonlocal band-to-band matrix elements needed for the full
random-phase approximation, dynamical response, exchange-correlation
kernels and ionic rearrangement. Applying the long-wavelength approximation
to microscopic variations within a cell adds model error. Sensitivity to
electronic smearing, $k$-point sampling, augmentation densities and grid
resolution requires checks independent of the linear solver residual.

The scalar estimate matches one limit of an interaction. It cannot establish
the shape of the short-distance barrier, a pair-specific dielectric response
or an exponential decay law over all distances. Substitution into the
[radial pair potential](pair.md) is a sensitivity experiment.
