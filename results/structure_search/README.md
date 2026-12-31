# Can a better structure bring the nuclei close enough?

**No structure we found comes close, and no metal did better than deuterium alone.** Makoto Learn searched 2,816 small cells for the one that makes a short D–D spacing cheapest. The best saving was 0.9 eV per pair, from pure deuterium at 200 GPa on fine settings. Useful fusion needs about 266 eV per pair.

The search covers four metals, one metal atom and one deuteron pair per cell. It cannot rule out every material. [The method notes](../../docs/structure_search.md) explain the search and its limits.

## How close is close enough?

One watt per cm³ needs 5.8 × 10⁻¹¹ fusions per second in each pair, at the deuterium density of PdD. With ordinary electrons, a pair reaches that rate when it has enough energy to come within **0.046 Å** before it has to tunnel. That takes **266 eV**. An ordinary D₂ molecule averages 0.76 Å and has 0.19 eV.

| Energy per pair (eV) | Closest approach before tunnelling (Å) | Fusions per second |
| ---: | ---: | ---: |
| 0.19, free D₂ | 0.65 | 10⁻⁶⁴ |
| 1 | 0.50 | 10⁻⁵⁹ |
| 10 | 0.32 | 10⁻⁴⁸ |
| 100 | 0.10 | 10⁻²² |
| 266 | 0.046 | 6 × 10⁻¹¹, gives 1 W/cm³ |

Rows from 1 eV up include the best saving found. The rates are estimates, good to about one power of ten for free D₂.

This does not conflict with the 0.086 Å in the [break-even study](../../docs/breakeven.md). That figure is the average spacing of a molecule with imaginary heavy electrons, which pull the nuclei together much harder than real ones.

## What the structures save

The table shows the energy each structure saves when the pair is held 0.35 Å apart, compared with a free D₂ molecule squeezed to the same spacing. **Negative numbers mean the structure makes it harder.**

| Structure | No pressure (eV) | 200 GPa, search settings (eV) | 200 GPa, fine settings (eV) | Cells calculated at this spacing |
| --- | ---: | ---: | ---: | ---: |
| Deuterium alone | 0.0 | +0.5 | **+0.94** | 117 |
| Ti + D₂ | −2.2 | −0.5 | −0.68 | 500 |
| Pd + D₂ | −2.4 | −1.6 | −1.25 | 549 |
| Zr + D₂ | −2.2 | −0.9 | −1.50 | 434 |
| Y + D₂ | −1.7 | −0.5 | −1.53 | 425 |

**At 200 GPa, use the fine column.** The search ran on a coarse 3³ momentum mesh to afford thousands of cells. The fine column uses a much denser mesh for the most promising cells of each kind. The two disagree by up to 1.0 eV and rank the metals differently. Zr and Y are too close to separate.

**Corrected on 31 December 2026.** The first version of this page recalculated only the best coarse cell of each kind. [Checking the runners-up](#did-the-coarse-mesh-hide-a-better-cell) found lower cells for deuterium, both squeezed and at rest. Deuterium alone moved from +0.92 to +0.94 eV and every metal fell by 0.14 eV. The order stayed the same.

Under pressure Ti and Y do save energy while the pair is still a normal molecule, by 1.9 and 1.3 eV at 0.75 Å. The benefit is gone by the time the pair reaches 0.35 Å.

**Going closer does not help the metals.** In the best cells without pressure, the cost levels off at 1.7 to 2.6 eV between 0.35 and 0.15 Å. This is expected. Once the two charges nearly merge, their electrons are [those of a helium atom](../../docs/united_atom.md), and the surrounding atoms can change little about them. Metals are also known to be poor hosts for helium.

## The structures

The [CIF files](structures) hold the best cell of each kind at 0.35 Å. H marks deuterium. These cells are not stable materials. Each one is the cheapest surrounding for a pair that is being forced together, and it would push the pair apart at once if released. At 200 GPa the fine settings chose the cell. [structures.csv](structures.csv) lists volume, shape and pair position of the best cells on search settings.

## Can the search be trusted?

| Check | Result |
| --- | --- |
| Finer electronic settings, no pressure | Savings change by at most 0.3 eV |
| Finer electronic settings, 200 GPa | Savings change by up to 1.0 eV. Deuterium alone stays best, 1.6 eV ahead of Ti |
| Finer check at 200 GPa of 86 squeezed cells and 23 of deuterium at rest | The best metal cells stayed best. Deuterium had lower cells, by 0.16 eV squeezed and 0.14 eV at rest |
| Pair turned from c to a, at 0.35 Å | Better by at most 0.2 eV |
| Random search, 100 calls each | Makoto was 0.05 eV worse for Ti and 0.24 eV better for Pd |
| Repeated zoom at 200 GPa | The third round gained 0.00 eV for Pd and Ti, 0.02 for Y and 0.04 for Zr. The second had gained up to 0.6 |
| Rate estimate for free D₂ | 10⁻⁶³·⁸ per second, against 10⁻⁶³·⁷ from the full solution |

- **Makoto was about as good as random search in the wide boxes.** Five variables and 100 calls are few. Zooming in around the best cells then helped in every case.
- **The search at 200 GPa settled, but on coarse settings.** The third zoom round improved every metal by less than 0.05 eV, the limit set beforehand. A metal would need another 1.6 eV to draw level with pure deuterium.
- **None of this affects the conclusion.** The savings would have to be hundreds of times larger.

## Did the coarse mesh hide a better cell?

For deuterium it did. We took every clearly different cell within 3 eV of the best coarse one, up to 30 of each kind, and calculated it again on a denser mesh. The lowest three of each kind then got the fine settings.

| 200 GPa | Cells rechecked | Lowest cell found, against the best coarse cell (eV) |
| --- | ---: | ---: |
| Deuterium alone, 0.35 Å | 17 | −0.16 |
| Pd + D₂, 0.35 Å | 23 | 0.00 |
| Ti + D₂, 0.35 Å | 20 | 0.00 |
| Zr + D₂, 0.35 Å | 15 | 0.00 |
| Y + D₂, 0.35 Å | 11 | 0.00 |
| Deuterium at rest, 0.75 Å | 23 | −0.14 |

- **Every saving is counted from deuterium at rest**, so a lower cell there makes each structure look worse. The search had ranked the new resting cell tenth.
- **Three cells of each kind were enough.** Going from the denser mesh to the fine settings shifts cells of one kind by nearly the same amount, within 0.07 eV. The first cell left out trailed by more than that in every kind, by about 0.10 eV at the least.
- **Still open.** These are the best cells among those calculated. Deuterium at rest was never searched in small steps as the squeezed cells were, so a lower one may exist. It would reduce every saving equally. The metals at rest were not rechecked either.

[runners.json](checks/runners.json) and [runners_rest.json](checks/runners_rest.json) list every cell at each stage. No calculation failed.

## What would have to change

Any structure is limited by its electrons, because they alone offset the repulsion between the nuclei. The search moved that balance by a few eV. Two known routes avoid the limit. A muon in place of an electron pulls the nuclei about 200 times closer, and hot plasma gives them thousands of eV to collide with. The [break-even study](../../docs/breakeven.md) compares both.

## Files

| File | Content |
| --- | --- |
| [summary.json](summary.json), [structures.csv](structures.csv) | Main results |
| [checks.csv](checks.csv), [checks](checks) | Independent checks |
| [energies.csv](energies.csv), [reference_energies.csv](reference_energies.csv) | Every calculated cell with its energy and settings |
| [searches](searches) | Each search with its limits and best cost after every call |
| [learn.json](learn.json) | Digests of the Makoto source used |
