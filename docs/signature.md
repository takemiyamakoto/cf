# Nested solves with signed pivots

At collision energy $E$ the symmetric matrix $A=H-E N$ may have positive and negative eigenvalues. The [boundary calculation](precision.md) needs repeated solutions of $AX=S^T$ at increasing basis sizes. A change in the number of negative directions can occur after any enlargement. A Cholesky factorization of a trailing Schur complement would fail in that case.

The [signed preconditioner](../src/cf/signature.py) uses pivoted $LDL^T$ on successive diagonal panels and retains both signs. It scales the rows and columns together with a positive diagonal matrix $G$. Its entries are $G_{ii}=\max(|A_{ii}|,|N_{ii}|)^{-1/2}$ for nonzero maxima, using the numerical values in MeV for $A$. An exactly zero maximum gives scale 1. We factor

$$
G A G=C J C^T,\qquad T=C^{-1}G,\qquad T A T^T=J.
$$

Here $J$ is diagonal with entries $+1$ or $-1$. The matrix $C$ is block lower triangular. In exact arithmetic the transformed system has every singular value equal to 1. This is a statement about the transformed linear solve at one energy. It does not change the overlap spectrum or restore information already lost to numerical error in the input matrices.

## How the panels work

Each panel starts with the scaled matrix rows and columns for the current block and every row below it. For previous columns $p$ and current columns $b$, a dense matrix product subtracts $C_{b:,p}J_p C_{b,p}^T$. We apply the Bunch–Kaufman factorization to the resulting diagonal panel $K$,

$$
P K P^T=L D L^T,\qquad D=Q \Lambda Q^T.
$$

$P$ permutes coordinates within this panel. $L$ is unit lower triangular and $D$ contains 1 × 1 and 2 × 2 blocks. We diagonalize each 2 × 2 block in place of taking the signs of its diagonal entries. For example, a block with zero diagonal and unit off-diagonal elements has eigenvalues $-1$ and $1$.

The diagonal factor and the remaining rows of this column are

$$
C_{bb}=P^T L Q |\Lambda|^{1/2},\qquad
J_b=\mathrm{sign}(\Lambda),\qquad
C_{\mathrm{below},b}=K_{\mathrm{below},b}\, C_{bb}^{-T} J_b,
$$

where $K_{\mathrm{below},b}$ denotes the updated off-diagonal panel. The implementation applies the inverses by triangular solves, permutations, pair rotations and diagonal rescaling. Each nonzero pivot eigenvalue enters at its full value. There is no truncation or eigenvalue floor.

The default panel width is 384. The factorization always ends a panel at each requested basis dimension. If a temporary boundary would create a singular pivot or excessive growth, we enlarge the panel up to the next requested dimension and repivot. For the growth check, an off-diagonal factor entry above $10^4\max(1,\sqrt{\max_{ij}|K_{ij}|})$ in absolute value triggers the retry, using all updated rows in the panel scale. An unavailable pivot at a requested dimension raises an error. The factorization cannot skip a requested dimension without losing its independent solve.

## Solves and diagnostics

For a leading section with a requested dimension, the corresponding prefix of the factors applies directly. The approximate inverse operation is $X=T^T J T B$. The [two-word residual calculation](precision.md) can use this operation for its initial solution and subsequent corrections. All signed factors use binary64. An ill-conditioned original system or a poor choice of panel boundaries can amplify rounding during the transformation.

`stats(k)` gives the dimension, number of panels, number of negative signs, number of 2 × 2 pivots, smallest and largest absolute eigenvalues of the pivot blocks, and ratio of largest to smallest diagonal scale. The inertia is computed in floating point and can change if a mode lies near numerical zero. The pivot magnitudes describe individual panels. Estimating singular values of the full matrix requires a separate calculation.

`check(h, n, k)` applies the transformation to a deterministic sample of three independent Gaussian vectors assembled as columns of $Z$. It reports

$$
\frac{\lVert T A T^T Z-J Z\rVert_F}{\lVert Z\rVert_F}.
$$

The multiplication uses the supplied original matrices. A small value tests the intended congruence on these probes. The sample cannot bound the worst direction. The residuals on the physical boundary sources and the changes under iterative refinement are separate checks.

To reproduce the controls, run `python -m pytest -q tests/test_signature.py tests/test_precision.py`. The [signed tests](../tests/test_signature.py) cover nested indefinite matrices, a singular intermediate pivot, additional negative modes beyond an initially positive section, severe diagonal scaling and comparison against an independently factored boundary solve.

```python
from cf import precision, signature

energy = 40e-6
solver = signature.factor(h, n, stops, energy)
for k in solver.stops:
    d, diagnostics = precision.refine(
        h[:k, :k], n[:k, :k], s[:, :k], energy, correction=solver.solve
    )
```
