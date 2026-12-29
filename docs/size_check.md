# How much do periodic copies of the moving pair matter?

The constrained calculation moves one D–D pair in every conventional cell. The repeated displacements can influence the calculated energy of bringing one pair together. This check increases the spacing between moving pairs along one direction while leaving the composition and all other nuclear positions fixed.

## Geometry and energy comparison

For unstrained cubic PdD and TiD₂, take sites 4 and 5 in the [catalog](../src/cf/crystals.py) (zero based). The bond points along [0 −1 −1] in PdD and [0 0 1] in TiD₂. Repeat the **undisplaced** cell twice along its third lattice vector. In this doubled cell only the first pair moves symmetrically about its midpoint. The corresponding pair in the other half remains on its original sites. Each doubled cell contains 16 atoms in PdD and 24 in TiD₂. The moving pair still repeats at the original spacing in the other two directions.

For each size we evaluate the fixed-site separation $d_0$, a 0.36 Å compression and separations of 1.10 Å and 0.60 Å. We use $d_0$ as a reference even when the constrained energy has a minimum elsewhere. The [original input files](../results/nonlinear/paths) use a half-shifted 2 × 2 × 2 grid. Doubling the cell folds the ±¼ points along the third reciprocal axis onto the same zone boundary. A half-shifted 2 × 2 × 1 mesh in the new cell therefore samples the corresponding points. Both sizes use the same PBE pseudopotentials, 56 and 580 Ry cutoffs, 0.20 eV Fermi–Dirac width and 10⁻⁷ Ry electronic self-consistency threshold. Each point is an independent self-consistent calculation with all ionic positions fixed.

Let $F_n(r)$ be the electronic free energy including ion repulsion, where $n$ counts conventional cells. The energy and force comparison uses

$$
D_n(r)=F_n(r)-F_n(d_0),\qquad
\Delta D(r)=D_2(r)-D_1(r),\qquad
F'_n(r)=\tfrac12(\mathbf f_4-\mathbf f_5)\cdot\hat{\mathbf e}_{45}.
$$

The axis points from site 4 to site 5. Each simulation cell contains one moving pair, so the full energy difference enters for both sizes. A positive $\Delta D$ means the doubled cell makes that compression more costly. The [table](../results/nonlinear/size/comparison.csv) records this difference as `change_ev` and the corresponding slope difference as `change_slope_ev_a`. The separate `reference_mismatch_ev` column measures $F_2(d_0)-2F_1(d_0)$, which should be close to zero for equal reciprocal-space sampling. It checks consistency before any atoms move.

## Results

| Crystal | Separation (Å) | $D_1$ (eV) | $D_2$ (eV) | Change (meV) | $F'_1$ (eV/Å) | $F'_2$ (eV/Å) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PdD | 2.5278 | -0.00807 | -0.02088 | -12.80 | +0.0338 | +0.0967 |
| PdD | 1.1000 | 1.10892 | 1.11060 | +1.68 | -2.5212 | -2.6290 |
| PdD | 0.6000 | 3.97791 | 4.03915 | +61.24 | -14.3760 | -14.4910 |
| TiD₂ | 1.8600 | 0.19763 | 0.19180 | -5.83 | -1.0885 | -1.0631 |
| TiD₂ | 1.1000 | 1.77843 | 1.75845 | -19.98 | -2.9817 | -2.9763 |
| TiD₂ | 0.6000 | 4.60694 | 4.58538 | -21.56 | -13.7228 | -13.7169 |

PdD shows why a constant energy shift cannot capture the effect of periodic copies. At a 0.36 Å compression the energy falls below the fixed-site value in both cells. Doubling the cell deepens that drop by 12.80 meV. The change is positive at 1.10 Å and reaches +61.24 meV at 0.60 Å. In TiD₂ it ranges from −5.83 meV at a 0.36 Å compression to −21.56 meV at 0.60 Å.

The fixed-site consistency check gives −1.17 µeV in PdD and −0.85 µeV in TiD₂. Numerical effects can remain in the differences, including coarse sampling of occupied electronic states and changes to the fast Fourier transform grid. For example, the doubled TiD₂ cell used a 72 × 72 × 135 charge grid at the original sites and a 72 × 72 × 144 grid under compression.

These calculations test one change of periodicity. The other ions remain fixed while the valence and semicore electrons respond self-consistently. Interactions with images persist in every direction. Four separations per material cannot establish a converged potential for a pair isolated from its periodic images. The gain calculations still use the complete conventional-cell paths. The [molecular comparison](hydrogen_check.md) addresses a different uncertainty, the accuracy of the hydrogen pseudopotential when the two nuclei approach one another.

## Reproduce the comparison

From the repository root with the Python package installed, the following command validates the input decks, geometries, self-consistency and forces in the archived Quantum ESPRESSO XML files and writes a fresh CSV offline.

```sh
python -m cf.size_check --replay results/nonlinear/size/pw.zip --out run/size-check
```

To repeat the eight doubled-cell calculations, put Quantum ESPRESSO 7.6's `pw.x` on the path or pass `--pw` with its location. The command reuses the two conventional-cell paths in the repository. Pass `--paths` to compare against a different directory of regenerated conventional-cell archives.

```sh
python -m cf.size_check --work run/size-scf --pseudo run/pseudo --download --out run/size-new
```

Omit `--download` to use an existing pseudopotential directory. The driver verifies the same [pseudopotential digests](../src/cf/qe.py) as the full calculation, runs one single-threaded electronic job at a time and resumes completed points with matching inputs. It writes `pw.zip` with eight input decks and eight raw XML files, and `comparison.csv` with the energy and slope checks.
