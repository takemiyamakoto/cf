# Refining the nuclear boundary calculation

The [boundary solver](../src/cf/precision.py) solves a linear system in the original scattering basis. It supplies an independent route to the surface derivative when it uses its own symmetric factorization. It can also reuse the solve from an existing basis transformation, in which case it checks the residual in the original basis.

Write $H$ and $N$ for the real symmetric Hamiltonian and overlap matrices, $S$ for the boundary-value rows, and $E$ for the collision energy in MeV. At the default energy of 40 eV, $E = 0.000040$ MeV. Let

$$
A=H-E N,\qquad B=S^T,\qquad AX=B,\qquad D=(SX)^{-1}.
$$

The desired output is $D$. Computing it needs one right-hand side per boundary channel. No dense inverse of $A$ is formed.

## Which operations use higher precision?

The initial solve uses a pivoted symmetric indefinite factorization in binary64. The implementation falls back to pivoted LU on SciPy versions without `dsytrs`. An optional caller-supplied solver may instead use a precomputed factorization or an eigensystem. Denote the resulting approximate inverse operation by $P$. Starting with $X_0=PB$, each refinement computes

$$
R_k=B-AX_k,\qquad \Delta_k=P R_k,\qquad X_{k+1}=X_k+\Delta_k.
$$

The [native residual calculation](../src/cf/precision.cpp) stores a number as a pair of binary64 values. TwoSum splits a sum into its rounded value and the rounding error. For a product $p=\operatorname{round}(ab)$, the explicit fused multiply-add $\operatorname{fma}(a,b,-p)$ recovers the error in $p$ in the usual range without underflow or overflow. The compiler must preserve the order of these operations. The build disables unsafe reassociation and implicit multiply-add contraction.

Each matrix entry $-H_{ij}+E N_{ij}$ is evaluated from the two original inputs during every residual pass. This matters when the energy shift is smaller than a rounding unit in $H$. The dot products include the low word of $X_k$, retain first-order cross terms, and accumulate two-word sums. The correction solve receives the residual rounded to binary64. Its result updates both words of $X_k$. The projection $SX_k$ uses the same two-word dot products. Its small inverse uses pivoted elimination with 50 decimal digits of working precision.

This is mixed precision. In the absence of exceptional values the two words can retain roughly 106 significant binary digits, with some loss from accumulated rounding and cancellation. Only the small final elimination uses decimal arithmetic. The matrix elements and the energy passed into this routine are binary64. Refinement cannot recover information lost when those inputs were produced. The returned derivative and optional response are rounded to binary64 after computing diagnostics.

## Interpreting the checks

| Field | Meaning |
| --- | --- |
| `iterations` | Number of corrections after the initial solve |
| `solve_rcond` | LAPACK estimate of the reciprocal condition number of the rounded linear system in the 1-norm. A value of zero with a supplied solver means no estimate was requested. |
| `initial_residual`, `refined_residual` | $\lVert R\rVert_F/\lVert B\rVert_F$ before and after refinement |
| `initial_backward_error`, `refined_backward_error` | $\lVert R\rVert_\infty/(\lVert A\rVert_\infty\lVert X\rVert_\infty+\lVert B\rVert_\infty)$ |
| `derivative_change` | $\lVert D_k-D_0\rVert_F/\lVert D_k\rVert_F$ |
| `last_derivative_change` | $\lVert D_k-D_{k-1}\rVert_F/\lVert D_k\rVert_F$ for at least one correction, zero otherwise |
| `derivative_asymmetry` | $\lVert D_k-D_k^T\rVert_F/\lVert D_k\rVert_F$ before rounding the result |

The residuals are measured on the two-word iterates. Recomputing with the rounded output generally gives a larger residual. The changes in $D$ measure sensitivity to the solve. They cannot certify the exact forward error, especially near a pole. A small backward error does not establish convergence in basis size, validate the interaction, or establish an uncertainty interval on a crystal rate.

## Numerical controls

Run `python -m pytest -q tests/test_precision.py` in an installed checkout with a C++17 compiler. [The tests](../tests/test_precision.py) use exact rational arithmetic as a reference for dot products and for a two-by-two matrix with an energy shift smaller than the rounding unit. In that example, binary64 subtraction alone gives $H-EN=H$ even though the shift changes the desired scalar derivative by more than four parts in ten billion. The tests also perturb an external solver deliberately and check that corrections recover the result of a separate factorization.

To use the default independent solve on supplied matrices, run

```python
from cf.precision import refine

derivative, diagnostics, response = refine(
    h, n, s, energy=40e-6, iterations=3, jobs=2, return_response=True
)
```

Pass `correction=solver` to reuse a solver. It must take a real matrix of right-hand sides in the original coordinates and return the same shape in the same coordinates. Each worker evaluates a separate set of rows without reordering a dot product. Apart from the input matrices and the factorization, the residual calculation needs storage proportional to the number of basis functions times the number of boundary channels.
