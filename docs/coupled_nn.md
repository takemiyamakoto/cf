# Refitting the central and tensor forces in the deuteron

The [first-order tensor calculation](tensor.md) found an estimated second-order energy shift of −3.32 MeV. That exceeds the original binding energy in magnitude. The [coupled solver](../src/cf/coupled_nn.py) lets the S and D waves act back on one another to all orders and refits both strengths. At the original triplet cutoff the refit gives **$C_t=-41.81573$ MeV and $C_T=-17.38835$ MeV/fm²**. An independent radial Hamiltonian has one bound level at the deuteron energy.

This is a nonperturbative solution of a specified **two-nucleon** model. The central and tensor interactions have a restricted Gaussian form and empirical inputs. No D–D fusion data enter the fit. A four-nucleon calculation that retains only the S component of each intrinsic deuteron still omits its internal D wave. The quality of that projection and the accuracy of the two-nucleon solution are separate questions.

## Data and force convention

The common input binding energy is $B=2.224575$ MeV. The target asymptotic D/S amplitude ratio is $\eta=0.0256\pm0.0004$ from [Rodning and Knutson](https://doi.org/10.1103/PhysRevC.41.898). [Schiavilla et al., Tables V and VI](https://arxiv.org/pdf/2102.02327#page=7) give these values and the triplet neutron–proton scattering length $a_t=5.419(7)$ fm and effective range $r_t=1.753(8)$ fm. The default calibration leaves both scattering observables as predictions. A separate fit adds $a_t$ as a third constraint.

Use the kinetic coefficient $K=\hbar^2/m_N=41.47$ MeV fm² and the central triplet cutoff $\Lambda_t=1.29624$ fm⁻¹ from the [original Hamiltonian](four_body.md#hamiltonian). For the spin-triplet, isospin-zero pair, let

$$
V_c=C_t e^{-(\Lambda_t r/2)^2},\qquad
V_T=C_T r^2 e^{-(\Lambda_T r/2)^2},\qquad
S_{12}=3(\boldsymbol\sigma_1\cdot\hat r)(\boldsymbol\sigma_2\cdot\hat r)
-\boldsymbol\sigma_1\cdot\boldsymbol\sigma_2.
$$

The interaction is $V_c+V_TS_{12}$. Its tensor shape comes from the traceless second derivative of a Gaussian as in [Schiavilla et al., Eqs. (2.7), (A14–15)](https://arxiv.org/pdf/2102.02327#page=19). All constant factors are absorbed into $C_T$. We fit a new set of couplings for each tensor cutoff. This model omits other operators in the general low-energy interaction, including an independent isotriplet tensor force.

## Coupled radial equations

In the ordered basis $({}^3S_1,{}^3D_1)$ the reduced radial equations read

$$
\left[-K\frac{d^2}{dr^2}\mathbf 1+
\begin{pmatrix}
 V_c & \sqrt{8}\,V_T\\
 \sqrt{8}\,V_T & V_c-2V_T+6K/r^2
\end{pmatrix}\right]\binom{u}{w}
=E\binom{u}{w}.
$$

The matrix includes the diagonal D-wave tensor term and both off-diagonal couplings. See [Pavón Valderrama and Ruiz Arriola, Eqs. (1–4)](https://arxiv.org/pdf/nucl-th/0504067#page=3) for the angular factors and exterior solutions. Their radial force differs from the Gaussian used here.

The boundary-value solver uses $f=u/r$ and $g=w/r^3$ with $f'(0)=g'(0)=0$. It solves the bound and scattering equations together for the same parameters. At $E=-B$ the initial convention $f(0)=1$ fixes an arbitrary overall scale. With $x=\sqrt{B/K}\,r$ and $p(x)=1+3/x+3/x^2$, the two logarithmic derivatives at the matching radius $R$ are those of

$$
u=A_S e^{-x},\qquad w=\eta A_S e^{-x}p(x).
$$

The ratio $w(R)/u(R)=\eta p(x_R)$ supplies the mixing condition. The fit varies $C_t$ and $C_T$ simultaneously. Across the examples below $R=14$ fm and both Gaussian factors are at most $e^{-49}$ there. The adaptive collocation tolerance is $10^{-9}$. Final normalization uses $\int_0^\infty (u^2+w^2)\,dr=1$, including analytic integrals of both exterior tails. The integrated $P_D=\int w^2\,dr$ depends on the interaction and its representation. The asymptotic ratio $\eta$ is the measured constraint.

At $E=0$ we match $u_0=1-r/a_t$ and $w_0\propto r^{-2}$. The boundary conditions $u_0-Ru_0'=1$ and $Rw_0'+2w_0=0$ yield $a_t=R/[1-u_0(R)]$. The optional third condition $u_0(R)=1-R/(5.419\ {\rm fm})$ lets $\Lambda_t$ vary. The effective range follows [Eqs. (46–47) of Pavón Valderrama and Ruiz Arriola](https://arxiv.org/pdf/nucl-th/0504067#page=10),

$$
r_t=2\int_0^R \left[(1-r/a_t)^2-u_0^2-w_0^2\right]dr
-\frac{2R}{3}w_0(R)^2.
$$

The last term integrates the zero-energy D wave beyond $R$.

## Results

Cutoffs are in fm⁻¹, $C_t$ in MeV, $C_T$ in MeV/fm², $A_S$ in fm$^{-1/2}$, and both scattering parameters in fm. Five rows hold the central cutoff fixed. The last three also fit the scattering length. Only one input changes at a time in the first five rows.

| $\Lambda_T$ | $\eta$ | $\Lambda_t$ | $C_t$ | $C_T$ | $A_S$ | $P_D$ (%) | $a_t$ | $r_t$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.29624 | 0.0256 | 1.29624 | −41.81573 | −17.38835 | 0.90863 | 4.8140 | 5.55288 | 1.94597 |
| 1.00000 | 0.0256 | 1.29624 | −60.56403 | −3.80193 | 0.90919 | 2.3196 | 5.54928 | 1.93421 |
| 1.60000 | 0.0256 | 1.29624 | +7.41025 | −68.03686 | 0.88138 | 7.9616 | 5.42877 | 1.79107 |
| 1.29624 | 0.0252 | 1.29624 | −42.88585 | −17.00024 | 0.90758 | 4.6671 | 5.54778 | 1.93927 |
| 1.29624 | 0.0260 | 1.29624 | −40.70738 | −17.78275 | 0.90971 | 4.9629 | 5.55809 | 1.95280 |
| 1.29624 | 0.0256 | 1.74259 | −75.27043 | −17.48126 | 0.88036 | 4.6787 | 5.41900 | 1.77224 |
| 1.00000 | 0.0256 | 1.52652 | −81.03331 | −3.83109 | 0.88178 | 2.2043 | 5.41900 | 1.76396 |
| 1.60000 | 0.0256 | 1.16531 | +5.90158 | −67.94921 | 0.87922 | 7.9673 | 5.41900 | 1.77896 |

The primary two-parameter fit overpredicts $a_t$ by 2.5% and $r_t$ by 11%. Fitting the scattering length reduces the effective-range discrepancy to 1.1% at the primary tensor cutoff. The highest tensor cutoff requires a repulsive central potential. These variations show how much short-distance physics the two binding observables leave unconstrained. They provide a sensitivity check without establishing a statistical uncertainty for the reaction.

## Independent checks and the scalar projection

The [tests](../tests/test_coupled_nn.py) build a symmetric finite-difference Hamiltonian directly in $u,w$ on a 64 fm interval. For every row they check both 0.02 and 0.01 fm steps. A sparse eigenvalue solve locates the deuteron. Cholesky factorization verifies positivity of $H-E_d+10^{-7}$ MeV. Pinning one S-wave grid value to zero also leaves a positive operator, so at most one negative eigenvalue exists by interlacing. For the remaining triplet-isosinglet channels, $L\ge2$ and the maximum eigenvalue of $S_{12}$ is 2. Since $V_T\le0$, the tests check positivity even for the lower potential $V_c+2V_T+6K/r^2$ on both grids.

The independent zero-energy box solution sets $u_0(64\ {\rm fm})=1$ and extracts the scattering length from its slope. Extrapolating away the leading squared-step error recovers $B,\eta,A_S,P_D,a_t,r_t$ within a relative $5\times10^{-7}$ of the collocation solution. This checks numerical consistency within the model.

The `waves` function returns both reduced radial components, including the exterior tails. The separate `s_cluster` helper projects $u$ onto the [Jacobi Gaussians](four_body.md#matrix-construction) by solving in their overlap metric. For $x=r/\sqrt{2}$, the exponent is $-a x^2/2=-a r^2/4$. The projected S component is rescaled to unit norm. For the primary fit, ten widths give overlap 0.9999994 with the normalized S component. This overlap excludes $w$. The returned cluster energy is the coupled pole $-B$. A central-only matrix acting on the scalar projection has its own expectation value, which must be accounted for separately when matching a many-body threshold.

## Reproduce

Run from the project root after [installation](../README.md#run-it).

```sh
python - <<'PY'
from cf.coupled_nn import calibrate

for vary_range in (False, True):
    for cutoff in (1.29624, 1.0, 1.6):
        print(calibrate(cutoff, fit_scattering=vary_range))
    if not vary_range:
        for ratio in (0.0252, 0.0260):
            print(calibrate(eta=ratio))
PY
python -m pytest -q tests/test_coupled_nn.py
```
