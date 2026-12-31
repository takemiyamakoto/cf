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
| Deuterium alone | 0.0 | +0.5 | **+0.9** | 117 |
| Ti + D₂ | −2.2 | −0.5 | −0.5 | 500 |
| Pd + D₂ | −2.4 | −1.6 | −1.1 | 549 |
| Zr + D₂ | −2.2 | −0.9 | −1.4 | 434 |
| Y + D₂ | −1.7 | −0.5 | −1.4 | 425 |

**At 200 GPa, use the fine column.** The search ran on a coarse 3³ momentum mesh to afford thousands of cells. The fine column recalculates only the best cell of each kind, on a much denser mesh. The two disagree by up to 0.9 eV and rank the metals differently. Zr and Y are too close to separate.

Under pressure Ti and Y do save energy while the pair is still a normal molecule, by 2.0 and 1.4 eV at 0.75 Å. The benefit is gone by the time the pair reaches 0.35 Å.

**Going closer does not help the metals.** In the best cells without pressure, the cost levels off at 1.7 to 2.6 eV between 0.35 and 0.15 Å. This is expected. Once the two charges nearly merge, their electrons are [those of a helium atom](../../docs/united_atom.md), and the surrounding atoms can change little about them. Metals are also known to be poor hosts for helium.

## The structures

The [CIF files](structures) hold the best cell of each kind at 0.35 Å. H marks deuterium. These cells are not stable materials. Each one is the cheapest surrounding for a pair that is being forced together, and it would push the pair apart at once if released. [structures.csv](structures.csv) lists volume, shape and pair position.

## Can the search be trusted?

| Check | Result |
| --- | --- |
| Finer electronic settings, no pressure | Savings change by at most 0.3 eV |
| Finer electronic settings, 200 GPa | Savings change by up to 0.9 eV. Deuterium alone stays best, 1.5 eV ahead of Ti |
| Pair turned from c to a, at 0.35 Å | Better by at most 0.2 eV |
| Random search, 100 calls each | Makoto was 0.05 eV worse for Ti and 0.24 eV better for Pd |
| Repeated zoom at 200 GPa | The third round gained 0.00 eV for Pd and Ti, 0.02 for Y and 0.04 for Zr. The second had gained up to 0.6 |
| Rate estimate for free D₂ | 10⁻⁶³·⁸ per second, against 10⁻⁶³·⁷ from the full solution |

- **Makoto was about as good as random search in the wide boxes.** Five variables and 100 calls are few. Zooming in around the best cells then helped in every case.
- **The search at 200 GPa settled, but on coarse settings.** The third zoom round improved every metal by less than 0.05 eV, the limit set beforehand. The coarse mesh could still have hidden better cells. We have not yet recalculated the runners-up on fine settings. A metal would need another 1.5 eV to draw level with pure deuterium.
- **None of this affects the conclusion.** The savings would have to be hundreds of times larger.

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
