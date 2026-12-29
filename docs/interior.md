# Four-body integrals inside the channel boundaries

[Crystal results](../results/interior/README.md) · [Calculation driver](../src/cf/interior_study.py) · [Spatial kernel](../src/cf/interior.cpp) · [Conditional moments](../src/cf/cut_moments.hpp)

## Where the boundary enters

The [earlier projection](restricted.md) estimated an interior correction using matrices in which the internal states had already been eliminated. The new calculation starts with individual four-body Gaussian products and applies the restrictions inside each matrix element. It then changes to an intrinsic eigenstate basis, selects radial spaces and solves the coupled system. No projected exterior correction is added to that solution.

Write the three mass-scaled Jacobi vectors as the rows of $X$. A basis function has a Gaussian $\exp[-\operatorname{tr}(X^T A X)/2]$ times a spin and isospin amplitude and up to two solid harmonics of degree two. The ket permutation $T$ acts on the exponent, the harmonic axes and the channel separation axis. For each permutation the integration region is

$$
\Omega = \{ X:\ |X^T u|<s,\quad |X^T v|<s \},\qquad v=T^T v_0.
$$

The physical separation axes before permutation are $(0,\sqrt{2/3},1/\sqrt3)$ for D–D and $(0,0,2/\sqrt3)$ for a nucleon plus a trimer. A compact four-body distortion has no asymptotic relative coordinate, so it introduces no cut of its own. An overlap involving one compact function has the cut of the other function. Two compact functions use the whole domain. These functions have positive Gaussian widths for all six pair separations.

For a fixed permutation use $B$ and $v$ in the rotated frame. The mass and kinetic forms before spin contraction, in the normalization convention of [solid.cpp](../src/cf/solid.cpp), are

$$
N_{ab}=\int_\Omega f_a^* f_b\,dX,\qquad
K_{ab}=\frac{\hbar^2}{2m_N}\int_\Omega \nabla f_a^*\cdot\nabla f_b\,dX.
$$

The gradients act on the smooth functions in the interior. Differentiating the indicator functions would define a different surface problem. The prescription uses the intersection of the partitions in each exchange matrix element. It assumes that independent radial channels and their direct surface amplitudes suffice at the join. A radius scan tests that assumption together with radial discretization and truncation of the internal space.

## Integrating the angular factors

Set $C=(A+B)^{-1}$. In the absence of cuts the scalar Gaussian integral is $\det(A+B)^{-3/2}$. For each Cartesian component, standardize the first cut and orthogonalize the second under the Gaussian measure. This gives independent standard three-vectors $Y,Z$ with cuts $|Y|<x$ and $|\rho Y+\sigma Z|<y$, where

$$
x=\frac{s}{\sqrt{u^T C u}},\quad y=\frac{s}{\sqrt{v^T C v}},\quad
\rho=\frac{u^T C v}{\sqrt{(u^T C u)(v^T C v)}},\quad \sigma^2=1-\rho^2.
$$

The implementation computes $\sigma$ from the orthogonalized axis. It keeps the sign of $\rho$. Axes with $\sigma<10^{-10}$ are treated as parallel and use the smaller standardized radius. A single cut uses the regularized lower gamma functions $P(k+3/2,x^2/2)$, including a positive series near zero. A standardized radius of at least 11 is treated as unrestricted to avoid evaluating negligible Gaussian tails. The higher angular moments have larger tails than the scalar overlap. This numerical shortcut supplies no certified error bound on an ill-conditioned solve.

For two independent cut axes define the source integral

$$
F(a,b)=\int_\Omega e^{a\cdot Y+b\cdot Z}\,d\gamma(Y,Z)
=\sum_{i+j+k\le5}\frac{m_{ijk}}{i!\,j!\,k!}
U^i V^j W^k+\cdots ,
$$

where $U=a^2/2$, $V=b^2/2$, $W=a\cdot b$ and $d\gamma$ is the standard normal measure. Degree five in the rotational invariants covers four solid harmonics plus the tensor vertex or the kinetic insertion. The constant term uses a bivariate normal rectangle evaluated by angular quadrature plus explicit boundary densities. For each homogeneous degree $n>0$, integration by parts against the Gaussian gives

$$
2n F_n=2(U+V)F_{n-1}-(\text{two boundary fluxes})_n.
$$

The first flux conditions on $Y=x\hat n$. The remaining probability is a shifted three-dimensional Gaussian ball integral. Its source derivatives and the angular average on the sphere give the coefficients. Rotation into the other standardized frame provides the second flux. [Independent quadrature tests](../tests/test_cut_moments.py) check all 56 coefficients, including odd powers of $W$ with a negative correlation.

With $p=Cu/\sqrt{u^T C u}$ and $q$ the corresponding orthogonalized second column, write

$$
D=C-pp^T-qq^T+pp^T L+qq^T M+(pq^T+qp^T)R.
$$

Replace each covariance edge in the unrestricted Wick graphs by $v_i^T D v_j$. After multiplication replace each monomial $L^i M^j R^k$ by $m_{ijk}$. The symbols are a bookkeeping device for angular contractions. In particular the restricted measure is not Gaussian. Multiplying separately averaged covariances would give the wrong fourth and higher moments. The original spin, charge, exchange and harmonic graph weights are retained.

## Kinetic and interaction terms

For a graph with lines $z_{ij}=v_i^T D v_j$ the gradient contraction contributes $3\operatorname{tr}(A D B)$ times the graph plus a sum in which a single line is replaced by

$$
v_i^T D(AB+BA)D v_j
  - d_i^T D v_j - d_j^T D v_i
  + \mathbf{1}_{\mathrm{opposite\ sides}}\,v_i^T v_j.
$$

Here $d_i=Bv_i$ for a bra vertex and $d_i=Av_i$ for a ket vertex. The four parts account for two derivatives on exponentials, one on each kind of factor, and two on different harmonics. The scalar and one-harmonic-per-side cases have an [independent reference](../src/cf/weak_reference.py) based on surface integrals and derivatives of scalar overlaps. It uses neither the source recurrence nor the production graph rule.

For each Gaussian pair force with axis $d$ and precision increment $\lambda dd^T$, use $p=Cd$, $h=d^T C d$, then update the covariance and determinant factor by

$$
C'=C-\frac{\lambda}{1+\lambda h}pp^T,\qquad
w'=(1+\lambda h)^{-3/2}.
$$

The physical cuts stay fixed while their standardized radii and correlation are recomputed using $C'$. The two central terms use their own ranges. The regulated tensor term adds a solid harmonic on the pair axis. The three-body force uses all three two-pair shifts on each of the four triples.

For $1/r$, transform the Gaussian representation with $t=\sqrt{\lambda h/(1+\lambda h)}$. The overall factor becomes $\sqrt{2/(\pi h)}$ and the covariance update is $C-t^2pp^T/h$. Integrate on $0\le t\le1$ with a Gauss–Legendre rule after setting $t=1-u^2$. The cut probability now varies with $t$, so the degree argument for the unrestricted five-point rule no longer applies. The original rule remains valid where both cuts are numerically inactive. [Interaction tests](../tests/test_interior_potentials.py) compare with direct spectator-distance quadrature and independently restricted Gaussian integrals.

## Boundary, excited states and inverse moments

The [basis solver](../src/cf/interior_basis.py) contracts the restricted matrices with all the intrinsic eigenvectors at each selected closed width. The D–D block uses unordered symmetric products, including double excitations. Each trimer product channel keeps all its excited states. Compact functions have zero surface sources. The only explicit surface correction converts the direct relative gradient to the reduced radial convention. For $u=rR$ and $v=rS$,

$$
\int_0^s r^2 R'S'\,dr = \int_0^s u'v'\,dr - \frac{u(s)v(s)}{s}.
$$

Add $+\kappa u(s)v(s)/s$ on each equal internal label in each direct channel with $\kappa=\hbar^2/(2\mu)$. The centrifugal contribution already enters through the solid harmonics. The code adds no duplicate free tail subtraction. The exit waves have orbital angular momentum $J$ and the entrance has orbital angular momentum zero. The closed functions use the finite interior variational boundary convention. There is no explicit continuum of external breakup waves.

Let $A=H-(2E_d+40\,\mathrm{eV})N$, $D=(60\,\mathrm{eV})N$, and let $B$ collect the open channel surface amplitudes. The response is

$$
G(z)=B^T(A-zD)^{-1}B,\qquad z=(E-40\,\mathrm{eV})/(60\,\mathrm{eV}).
$$

The full selected matrix is solved with zero right-hand sides on interior states. By block elimination this yields the same open response as eliminating the closed states at that energy. It retains the dependence of those states on collision energy. The code computes seven Taylor orders beyond the constant by repeated full inverse actions. It verifies the endpoint Green matrices by separate factorizations at 0 and 100 eV and checks partial currents before and after [transport](surface_transport.md) to the common 40 fm surface.

## Numerical scope

- The weak-form spatial kernel, moment recurrences, force parameters, spin weights, primitive normalization factors and spatial rotations use binary64. Signed contractions over operators and permutations, multiplication by the normalization factors, the change of intrinsic basis and residual refinement retain two words. Intrinsic coordinates and some factorization steps retain the [existing precision limits](paired.md#crystal-inputs-and-limits). External propagation and the independent crystal readout use 50 decimal digits with guard digits.
- The [entrance screen](../results/interior/expanded/scattering/screen.csv) tests leading radial subsets in the D–D block alone with two-word pivots. The [full-system checks](../results/interior/expanded/scattering/diagnostics.csv) test the overlap and $H-(2E_d-35\,\mathrm{MeV})N$, using a two-word Cholesky check for failed or very poorly conditioned high-word factorizations. The full calculation also checks residuals, positive partial currents and degree-five versus degree-seven current changes below $10^{-7}$ over 41 energies. No eigenvalue is clipped.
- The [nested internal grids](../src/cf/interior_basis.py) remove one deuteron length or one trimer length pair at a time. At each deletion the retained subset minimizes the isolated deuteron energy or the sum of the isolated trimer energies. The isolated states and thresholds are solved anew. No crystal gain enters the choice. Each trimer length pair supplies two S and two D components.
- These calculations model the regulated [nuclear interaction](coupled_nn.md) and the previously computed [electronic and vibrational trajectories](extended_replay.md). The finite internal states approximate virtual breakup. Matrix elements are integrated directly in the stated domains, while accuracy still depends on basis completeness, the boundary convention and the interaction model.


## Which bases are compared

The [schedule](../src/cf/interior_study.py) varies one parameter at a time. The reference sits at the intersection of the open, closed, compact, first two internal and 16-width radius scans. It uses 12 deuteron states, 36 states per trimer, 16 open widths, six closed widths, 128 compact functions per block, a 26 fm interface and 32 Coulomb nodes. Choosing this common point makes the separate sensitivities comparable. It does not select a best estimate of the absolute rate.

| Grid | Deuteron lengths | Trimer length pairs | Maximum compact count per block | Open widths in primitive matrices |
| --- | ---: | ---: | ---: | ---: |
| Small | 4 | 4 | 48 | 18 |
| Large, including the reference | 6 | 9 | 128 | 18 |
| Extended | 7 | 16 | 128 | 16 |
| Wide | 10 | 9 | 128 | 16 |
| Joint | 10 | 16 | 128 | 18 |

The small, large and extended calculations start from separate [optimized length tables](../src/cf/intrinsic.py). The wide calculation supplements the seven deuteron lengths with the [previous extra scales](../src/cf/intrinsic_extension.py) of 0.45, 10.7 and 1.80 fm and uses the large trimer grid. Only **within** each internal scan are successive subspaces nested. The joint grid uses all ten deuteron lengths and 16 trimer pairs together. Even this calculation uses smaller internal grids than the [earlier uncut calculation](paired.md), which reached 26 and 136 states respectively.

With $d$ deuteron lengths there are $2d$ internal states and $d(2d+1)$ symmetric two-deuteron products. With $t$ trimer pairs there are $4t$ states per trimer. For $o$ open widths, $c$ closed widths and $m$ compact functions per block the selected dimension is

$$
(3+J)o + c\left[d(2d+1)-1+(2+J)(4t-1)\right] + (2+J)m .
$$

The [nuclear manifest](../results/interior/expanded/scattering/convergence.csv) gives both dimensions, all width indices, the energy release of each branch, threshold scattering lengths and six partial reaction factors. The [sequence](../results/interior/expanded/scattering/sequence.csv) reuses a solution when different scans visit exactly the same case. Width indices refer to the [common relative grid](../src/cf/paired_basis.py). The first 15 lengths span 0.60 to 12 fm and the last three are 15, 22 and 36 fm. The open scan retains both short and long scales at the early steps. The screening table always uses the first 15 through the maximum number of widths available in each primitive grid.

## Testing the largest grid

The [joint comparison](../results/interior/joint.csv) checks six independent changes at the same point. The point has 20 deuteron states, 64 states per trimer, 18 open widths, six closed widths, 128 compact functions per block, 32 Coulomb nodes and a join at 33 fm. Its primitive matrices have dimensions 6,340 and 8,900. Both angular sectors keep every symmetric pair of the selected deuteron states at each closed width.

| Quantity | Sequence |
| --- | --- |
| Join radius (fm) | 30, 31, 32, 33 |
| Deuteron lengths | 7, 8, 9, 10 |
| Trimer length pairs | 13, 14, 15, 16 |
| Open widths | 15, 16, 17, 18 |
| Compact functions per block | 32, 64, 96, 128 |
| Closed widths | 6, 7, 8, 9 |

All six scans hold the other five parameters fixed at the common point. The closed scan starts there and the others end there. The open scan at 33 fm retains the three outer lengths throughout and fills gaps at indices 4, 9 and 1, in that order. The earlier 26 fm scan also examines adding the two longest lengths. We report the 33 fm rates even when a check fails. Choosing the largest radius tested does not establish that it is asymptotic.

For each crystal the [report](../src/cf/interior_report.py) selects the most favorable direct pulse on the finest available mesh at this common point. The convergence test itself uses every direct pulse and every direct thermal setting. It demands changes below 1% on all three successive steps in each direction, for both the [driven observables](../src/cf/resolved_compare.py) and the [thermal channels](thermal_stability.md). The report also lists the largest changes in the summed driven rate, summed thermal rate and gross gain separately. These diagnostics show when small or opposing channel changes have little effect on the totals. The decision on full convergence always includes every measured channel. Passing this finite test would still leave possible bias from other partial waves, the fitted force, the boundary prescription, the electronic model and correlated changes among the parameters.

## Reproduction

Start at the root of an [installed checkout](../README.md#run-it) with a C++17 compiler available as `c++` or `$CXX`. Choose an empty working directory for the calculation. For a full rebuild, budget several GiB per simultaneous solve, with additional memory for temporary dense matrix products. For example, four binary64 arrays of dimension 8,900 alone require about 2.36 GiB. The driver builds one grid, radius and quadrature order per spin sector at a time. Only the paired response coefficients and numerical diagnostics are archived.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
root=run/interior
out="$root/expanded"
python -m cf.interior_study --out "$out/scattering" --jobs 6
python -m cf.interior_probes "$out/scattering/operators.csv"
```

To repeat just the crystal and energy calculations, replace both Python commands above with the following.

```sh
mkdir -p "$out"
cp -R results/interior/expanded/scattering "$out/"
```

In either case, continue with the same replay. The cache holds only the common electronic, vibrational and work inputs to the [weak-loss calculation](extended_replay.md). The two 50-digit audits use the reference and joint nuclear solutions with the same exterior data. The finite-time check reads the [existing tail norms](../results/nuclear/window_bound.csv) and verifies that the pulse labels, mesh, duration and work match before recomputing the conditional energy ceiling. The [independent derivation](window_bound.md) gives the assumptions and how to rebuild those inputs.

```sh
python -m cf.extended_replay --scattering "$out/scattering" --out "$out" \
    --cache "$root/exteriors" --jobs 6 --verify --refine
python -m cf.thermal_stability --source "$out"
python -m cf.resolved_compare --source "$root" --out "$root" --series expanded
python -m cf.precise_replay --source "$out" --cache "$root/exteriors" --jobs 6
python -m cf.interior_report "$root"
python -m cf.interior_figure "$root"

# Audit the common 33 fm point independently as the only nuclear input.
check="$root/jointcheck"
mkdir -p "$check/scattering"
cp "$out/scattering/joint_d10_t16_s33_q32_o18_c6_b128.npz" "$check/scattering/primary.npz"
python -m cf.extended_replay --scattering "$check/scattering" --out "$check" \
    --cache "$root/exteriors" --jobs 6 --verify --refine
python -m cf.precise_replay --source "$check" --cache "$root/exteriors" \
    --out "$out/joint_precision.csv" --jobs 6
for file in summary.json leaders.csv refinement.csv; do
    cp "$check/$file" "$out/joint_$file"
done
python -m pytest -q tests/test_interior*.py tests/test_cut_moments.py tests/test_weak_reference.py
```

The archived run used batches of independent spin and radius calculations, reused identical primitive matrices and checked the reference pulse and equilibrium tables against the separately audited run. Different numerical libraries, worker counts and compilers may affect low words, especially near a small pivot. The tests read the committed tables. Use the generated `stability.csv`, `expanded/thermal_steps.csv` and `expanded/scattering/diagnostics.csv` to evaluate a fresh run.
