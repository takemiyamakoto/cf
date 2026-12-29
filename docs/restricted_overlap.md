# Scalar overlaps at two radial boundaries

The [reference implementation](../src/cf/restricted_overlap.py) checks a specific question about the inner join. How much of an individual antisymmetrized Gaussian overlap lies outside the integration region when the bra and ket use different cluster partitions?

## How the two cuts enter

For each of the three spatial components, let $X$ collect the three mass-scaled Jacobi coordinates. For ket permutation $T$, the combined precision and covariance are $M=A+T^TBT$ and $C=M^{-1}$. The unrestricted spatial integral in the [four-body convention](../src/cf/solid.cpp) is $\det(M)^{-3/2}$. The bra and ket separation vectors are the three-component quantities formed from $u^TX$ and $v^TX$, where **the ket axis must be permuted** by $v=T^Tv_0$.

The physical D–D axis is $(0,\sqrt{2/3},1/\sqrt 3)$ and the particle–trimer axis is $(0,0,2/\sqrt 3)$. For cut radii $R_a,R_b$ write

$$
x=R_a/\sqrt{u^TCu},\qquad y=R_b/\sqrt{v^TCv},\qquad
\rho=\frac{|u^TCv|}{\sqrt{(u^TCu)(v^TCv)}}.
$$

The desired integral equals the unrestricted integral times the joint probability for two correlated Maxwell radii below $x,y$. With $b=1-\rho^2$ and $P$ the regularized lower incomplete gamma function, this probability is

$$
b^{3/2}\sum_{k=0}^{\infty}
\frac{(3/2)_k \rho^{2k}}{k!}
P\left(k+\tfrac32,\frac{x^2}{2b}\right)
P\left(k+\tfrac32,\frac{y^2}{2b}\right).
$$

This follows by integrating the relative orientation of the two vectors, expanding $\sinh(z)/z$ with $z=\rho r s/b$ for standardized radii $r,s$, then integrating the radial moments. Both gamma factors decrease with $k$. Once the ratio of successive weights drops below one, a geometric tail bounds the remaining positive terms in exact arithmetic.

For a single cut the answer is $P(3/2,x^2/2)$. Parallel axes use the smaller standardized radius. For $0.96<\rho<1$ the code integrates the conditional noncentral chi probability against the first Maxwell density to avoid a slowly converging series. It computes $\sqrt b$ using the cross product of the two axes to avoid cancellation. The calculation uses 50 decimal digits plus 18 guard digits by default. The supplied primitive matrices and spin weights retain their original input precision.

## Diffuse functions on grid nine

The [benchmark table](../results/restricted/expanded/scattering/restricted.csv) uses scalar $J=0$ rows with two 15.4 fm deuteron lengths and a triton primitive of lengths 3.60 and 5.30 fm with spin label 1. The table includes primitive normalization and the 24-permutation spin and isospin sum. It omits the coefficients used to contract the cluster eigenstates.

| Open length | Join | Matrix element | Full | Cut direct terms only | Cut all terms |
| ---: | ---: | --- | ---: | ---: | ---: |
| 12 fm | 26 fm | D–D self | 0.485291 | 0.477110 | 0.460447 |
| 36 fm | 26 fm | D–D self | 0.396378 | 0.132778 | 0.097384 |
| 36 fm | 26 fm | D–D to proton–triton | 0.015975 | 0.015975 | 0.006980 |
| 36 fm | 32 fm | D–D to proton–triton | 0.015975 | 0.015975 | 0.009960 |

Direct terms preserve the partition, including interchanging whole deuterons. The last column imposes both indicators inside every permutation integral. The difference isolates the exchange and rearrangement contribution outside the two boundaries. These examples demonstrate sensitivity of particular diffuse basis functions. They give no rate or bound on the error of a contracted reaction calculation.

A full extension would also require angular and kinetic moments, boundary contributions in the kinetic weak form, and all potential terms. Differentiating the restricted integral with respect to the entries of $M$ at fixed physical axes and radii provides scalar polynomial moments. The present benchmark covers the scalar overlap only.

## Accuracy of the projected exchange cutoff

The [projection benchmark](../src/cf/restricted_benchmark.py) fixes the same diffuse internal functions across all 18 radial lengths. For each channel pair it builds the unrestricted direct and exchange matrices $D$ and $K$ by summing the normalized Gaussian determinants with the permutation weights. It checks the full and direct-only cut diagonal entries against the independent reference before applying the projection.

For an S wave of radial length $L_i$ on both sides, join $s$ and [radial map](../src/cf/restricted_match.py) $T_r$ of tail rank $r$, the estimated overlap is

$$
D_{ii}\,P\left(\tfrac32,(s/L_i)^2\right)+(T_r^T K T_r)_{ii}.
$$

The first term imposes the exact direct cut. The second subtracts a projection of the exterior radial function on each leg of the exchange matrix. At rank zero the map is the identity and exchange remains uncut. For this benchmark the determinants and matrix products use binary64 and the high word of the map. The [96 results](../results/restricted/expanded/scattering/projection.csv) compare each estimate with the corresponding two-cut reference. Relative errors divide the absolute error by the magnitude of that total reference overlap.

| Tail rank | Max absolute error | Median absolute error | Max relative error |
| ---: | ---: | ---: | ---: |
| 0 | 0.0353944 | 0.00324110 | 128.88% |
| 1 | 0.0292068 | 0.00313068 | 91.60% |
| 2 | 0.0125847 | 0.000605644 | 27.16% |
| 3 | 0.00388741 | 0.000423883 | 8.42% |
| 4 | 0.00366916 | 0.000471011 | 7.36% |
| 5 | 0.00262730 | 0.000414850 | 6.77% |
| 6 | 0.00141019 | 0.000348689 | 6.82% |
| 18 | 0.0000106401 | 0.00000113196 | 0.1068% |

For rank zero the largest absolute error occurs in the 36 fm D–D self overlap at a 26 fm join. At rank 18 it occurs in the 36 fm D–D to proton–triton overlap at a 32 fm join. Rank 18 performs best on these 12 individual entries. This test leaves open whether a projected coupled overlap remains positive and whether the reaction rates converge.

## Reproduction

Run `python -m pytest -q tests/test_restricted_overlap.py tests/test_restricted_benchmark.py` for direct radial quadrature, an independent angular boundary identity, permutation checks, limiting cases, unequal-width kernels and the archived projection sweep. To generate both tables in a working directory, run

```python
from pathlib import Path
from cf import restricted_benchmark, restricted_overlap, study

rows = list(restricted_overlap.examples())
study.save_csv(Path("restricted.csv"), rows)
study.save_csv(Path("projection.csv"), restricted_benchmark.compare(rows))
```
