# Which displacement patterns can a crystal support geometrically?

The relative motion of one isolated pair can be a poor guide to a whole crystal. A deuteron shared by several bonds has only one displacement vector. It cannot move in independently chosen directions for each bond.

The [wave search](../src/cf/waves.py) assigns each D site a complex three-component displacement $u_i$ in the reference cell. In cell $R$, its motion is the real part of $u_i \exp[2\pi i q\cdot R-i\omega t]$. Here $R$ is an integer translation, and $q$ uses the reciprocal basis of the **supplied conventional cell**. For a bond from $i$ to the image of $j$ in cell $S$, the first-order change in length is the real part of the corresponding component of

$$
[B(q)u]_b=\hat d_b\cdot(e^{2\pi i q\cdot S}u_j-u_i).
$$

$\hat d_b$ points along the unperturbed bond. Translation of every site by the same vector at $q=0$ therefore gives zero stretch. A zone-centre optical pattern, in which the sites inside the cell move differently, can give a large stretch. Cell choice folds wave vectors, so an apparent zone centre in a conventional cell need not be the primitive zone centre.

## Search and independent check

For $N$ D sites and $M$ nearest bonds, maximize the root-mean-square (RMS) length change per RMS D displacement. Averaging the two real oscillations over a period gives the same factor of one half in both mean squares. Singular value decomposition gives

$$
G(q)=\sqrt{N/M}\,\sigma_{\max}(B(q)).
$$

This optimizes over all site polarizations, allowing arbitrary relative phases. An independent upper bound uses $|x-y|^2\leq 2(|x|^2+|y|^2)$. Summing over bonds and collecting terms at each endpoint gives

$$
G(q)^2 \leq \frac{2N}{M}\max_i\lambda_{\max}\left(\sum_{b\ni i}\hat d_b\hat d_b^{\mathsf T}\right).
$$

A periodic self-bond contributes at both endpoints. This bound holds at any wave vector. Every reference geometry reaches its respective bound on the six-point-per-axis grid within floating-point error.

| Geometry | Largest RMS stretch / RMS site motion |
| --- | ---: |
| PdD, cubic TiD₂, YD₂ | 1.155 |
| PdD₀.₇₅, ZrD₁.₅, TiD2_v2_2, TiD2_v2_3 | 1.414 |
| TiD2_v2_1 | 1.309 |
| Tetragonal TiD₂ and ZrD₂ | 2.000 |

The tetragonal structures have a short axial shell. Opposing longitudinal shifts double the change in separation along that axis, while the next shell is excluded from this objective. This is why comparing these maxima alone cannot rank materials for fusion.

Run `cf waves --mesh 6 --out run/waves`. The [table](../results/reference/waves.csv) includes every sampled reciprocal coordinate. The [polarization file](../results/reference/waves.json) contains the deuterium sites, the cell, one maximizing vector per structure and the multiplicity of the largest singular value at that vector's wave vector. Real and imaginary arrays have one row per D site. Vectors are normalized to unit RMS displacement amplitude. Phases and bases within degenerate subspaces are arbitrary.

This is a **kinematic constraint**. The optimization imposes no equation of motion, phonon dispersion, electronic response or external coupling. Actual phonons occupy a smaller set of possible motions. $G$ is dimensionless and cannot multiply a probability or a rate. The [driven pair](dynamics.md) calculation has a separate dynamical model. Nuclear amplitudes from different bonds are never summed as if they had identical final states.
