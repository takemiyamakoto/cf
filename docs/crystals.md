# Periodic structures and vibrational inputs

[The catalog](../src/cf/materials.json) stores ideal coordinates by site type, lattice dimensions in Å, one local vibrational energy per model in meV, and source links. All seven cases represent ordered infinite crystals. The same geometries at different temperatures, strains or drives are sensitivity scenarios. Their phase stability, thermodynamic accessibility and lifetimes have not been established by this calculation.

## Input provenance

Each cell has four metal atoms at the FCC fractional positions. Tetragonal variants use the same fractional basis in a face-centred tetragonal conventional cell. Octahedral sites are these positions shifted by (½, ½, ½) modulo one. Tetrahedral sites are all eight combinations of ¼ and ¾.

| Key | Host cell a, c (Å) | D sites | Closest pair (Å) | Optical proxy (meV) |
| --- | --- | --- | ---: | ---: |
| PdD | 4.084, 4.084 | 4 octahedral | 2.8878 | 37 |
| PdD075 | 4.03932, 4.03932 | 3 octahedral | 2.8562 | 37 |
| TiD2 | 4.44, 4.44 | 8 tetrahedral | 2.2200 | 100.45 |
| TiD2_tet | 4.46, 4.39 | 8 tetrahedral | 2.1950 | 100.45 |
| ZrD2 | 4.999, 4.433 | 8 tetrahedral | 2.2165 | 103.98 |
| ZrD15 | 4.775, 4.775 | 6 tetrahedral | 2.3875 | 103.98 |
| YD2 | 5.199, 5.199 | 8 tetrahedral | 2.5995 | 88.1 |

**Palladium.** [Schirber and Morosin](https://doi.org/10.1103/PhysRevB.12.117) measured the lattice slope at 77 K over 0.8 < D/Pd < 0.98. Both endpoints here involve extrapolation. Their full-loading estimate is 4.084 Å. We use 4.084 exp[0.044 (0.75 − 1)] Å at 75% occupancy, removing the body-centre D. [Antonov et al.](https://doi.org/10.1016/j.jallcom.2022.164208) identify the main optical peak of PdD at 37 meV. We use it at both concentrations.

**Titanium.** The cubic prototype adopts the experimental TiH₂ value in [Smithson et al., Table II](https://doi.org/10.1103/PhysRevB.66.144107). The second geometry uses a [neutron diffraction assignment to TiD₁.₉₈](https://orbit.dtu.dk/files/55831261/ris_m_2806.pdf#page=9) in a mixed sample and rounds occupancy to full. The measured TiH₂ one-phonon energy is [142 ± 6 meV, with substantial spectral width](https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nbsspecialpublication301.pdf#page=333). Harmonic scaling gives about 100 ± 4 meV before accounting for differences in structure or force constants.

**Zirconium.** We use [relaxed hydride cells for tetragonal ε-ZrH₂ and cubic δ-ZrH₁.₅](https://curie.pnnl.gov/sites/default/files/sandiadocs/M2FT-13SN0810031-Model-for-Simulation-of-Hydride-Precipitation-in-Zr-Based-Used-Fuel-Claddings-A-Status-Report-on-Current.pdf#page=19). The latter has two imposed vacancies on a body diagonal of the D cube. [Isotope-dependent lattice spacings](https://www.sciencedirect.com/science/article/pii/S0925838801014487) introduce systematic uncertainty. We transfer the [147 meV ZrH₂ oscillator approximation](https://pmc.ncbi.nlm.nih.gov/articles/PMC13273712/) to both models after isotope scaling.

**Yttrium.** We approximate the lattice by [bulk YH₂, Table I](https://research.vu.nl/ws/files/1727955/B55.pdf#page=6). The [NIST measurement of a D defect in YH₂](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nistir5594.pdf#page=25) supplies a local energy. Coupled neighbours split the spectrum. The full YD₂ phonon band may give a different effective energy.

For titanium and zirconium we multiply the H energy by the square root of the [neutral isotope mass ratio](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=H), assuming unchanged stiffness and a stationary host. The decimals preserve arithmetic only. All tabulated quanta compress many dispersive vibrations to one energy. Even a measured single-site vibrational peak leaves the coupled pair's relative curvature uncertain. In particular, these data do not determine phase memory, contact density or electronic screening.

## Counting and symmetry

For a cell with lattice vectors as rows of A, the D density in m⁻³ is 10³⁰ times the site count divided by |det A| in Å³. Each bond vector is r[j] − r[i] + S A for integer translation S. The algorithm counts (i, j, S) and (j, i, −S) once. This includes i = j across distinct images. Shells merge distances within 10⁻⁸ Å of the shortest member. They group by radius only. Different bond directions and different local environments can share a radius. The bond list retains the full vectors for calculations that distinguish them.

The default radial cutoff is 4.2 Å. Changing the cutoff can introduce or remove entire shells under strain. Compare shell lists explicitly when interpreting discontinuities. The isotropic strain parameter scales every distance by (1 + strain) and retains fractional coordinates, composition and oscillator energy. It imposes geometry without a strain-energy or relaxation model.

```python
from cf.crystals import Crystal, catalog, shells, vacancy_orderings

parent = catalog()["TiD2"]
for order in vacancy_orderings(parent, n_vacancies=2):
    first = shells(order.crystal)[0]
    print(order.crystal.name, order.removed, order.multiplicity, first.pairs_per_cell)
```

The symmetry operations from spglib act as permutations of the D sites in the parent cell. Removing two sites from the eight-site cube gives 28 configurations. Equivalent patterns collapse into the 12 edges, 12 face diagonals and 4 body diagonals. The representative cells have 14, 12 and 12 first-shell D pairs respectively. The degeneracy counts configurations only. A thermal population would require formation energies and entropies. Slug numbering follows lexicographic order of the removed ASE indices. Keep the same parent atom ordering to compare slugs.

A larger periodic model permits longer vacancy patterns. Enumeration defaults to at most 50,000 raw combinations per call. The example below illustrates the geometry API for custom studies.

```python
larger = Crystal("two_cells", parent.atoms.repeat((2, 1, 1)), parent.quantum_mev)
strained = larger.strained(-0.01)
print(strained.density_d_m3, shells(strained, cutoff_a=5.0)[0])
```

For a single fully occupied CIF structure, use
`Crystal.from_cif(path, name="sample", quantum_mev=measured_energy)`.
ASE expands symmetry and every atomic-number-one position is assigned the D mass. Use pure deuteration or explicit vacancies. Mixed H/D samples require an isotope-aware extension. Represent disorder with explicit ordered supercells. Partial occupancy entries visible to ASE are rejected. Verify site counts, distances and source data after import, since unusual CIF conventions can require manual interpretation.
