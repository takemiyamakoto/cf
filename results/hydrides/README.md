# Ranking of 20 additional hydride structures

**No structure comes near a useful rate, and most of the order is not settled.** Three phases that exist only above about 90 GPa (`CeD9`, `LaD10`, `YD6`) lead under every assumption tried, a median of 23 to 27 orders of magnitude above the best refined rate of the original seven. At their most favourable settings they reach about the rate of an ordinary free D₂ molecule. That is still at least **52 orders of magnitude** short of one watt per cm³. Among crystals that can be handled at low pressure, `NdNiInD`, `CeNiInD` and `LaNiInD` usually come first, but not reliably.

![Rates and rank ranges of 27 crystals](ranking.png)

All rates here are model output from the inexpensive [pair model](../../docs/pair.md), at 300 K and without a drive. They are not measurements. [The structure notes](../../docs/hydrides.md) give the source of every lattice, position and vibrational energy. This is a ranking only and makes no energy claim.

## Ranking

Rates are log₁₀ values. The three rates per pair use screening lengths of 0.2, 0.4 and 0.6 Å with the middle vibrational energy. The rate per volume is in events per second per cm³ at 0.4 Å. Each rank range covers 90% of 20,000 draws among 27 crystals. "Shared" gives all crystals the same unknown screening length. "Separate" gives each its own. Rows are sorted by median rate, which is a convenience and not a result.

| Crystal | Set | Closest D–D (Å) | Per pair at 0.2 / 0.4 / 0.6 Å | Per cm³ | Rank, shared | Rank, separate | Rank per volume, separate |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: |
| `CeD9` | added, 100 GPa | 1.11 | −64 / −75 / −77 | −52 | 1–2 | 1–3 | 1–4 |
| `LaD10` | added, 150 GPa | 1.14 | −65 / −76 / −78 | −52 | 1–2 | 1–4 | 1–4 |
| `YD6` | added, 170 GPa | 1.25 | −67 / −79 / −82 | −56 | 3–3 | 1–6 | 1–5 |
| `FeD5` | added, 150 GPa | 1.33 | −72 / −84 / −88 | −61 | 4–7 | 2–9 | 2–9 |
| `D3S` | added, 173 GPa | 1.52 | −74 / −89 / −94 | −66 | 4–10 | 3–12 | 2–12 |
| `AlD3_109GPa` | added, 109 GPa | 1.54 | −76 / −91 / −95 | −68 | 4–12 | 3–13 | 3–13 |
| `NdNiInD` | added | 1.56 | −76 / −91 / −96 | −69 | 5–12 | 3–13 | 4–14 |
| `CeNiInD` | added | 1.61 | −77 / −93 / −98 | −71 | 5–14 | 4–15 | 4–15 |
| `LaNiInD` | added | 1.64 | −78 / −94 / −99 | −72 | 5–15 | 4–15 | 4–16 |
| `ZrV2D6` | added | 2.01 | −78 / −98 / −106 | −76 | 6–16 | 4–19 | 4–19 |
| `Th2AlD4` | added | 1.97 | −82 / −101 / −108 | −78 | 10–16 | 6–19 | 6–20 |
| `YD3` | added | 2.06 | −81 / −101 / −109 | −78 | 6–21 | 4–22 | 5–23 |
| `UD3` | added | 2.06 | −83 / −102 / −110 | −80 | 10–18 | 6–21 | 6–21 |
| `PdD075` | original | 2.86 | −77 / −103 / −117 | −80 | 9–17 | 4–23 | 4–23 |
| `PdD` | original | 2.89 | −77 / −103 / −118 | −80 | 10–18 | 5–23 | 4–23 |
| `K2ReD9` | added | 1.90 | −87 / −104 / −111 | −82 | 8–24 | 6–24 | 6–24 |
| `LaD3` | added | 2.43 | −84 / −106 / −117 | −83 | 11–22 | 6–24 | 6–24 |
| `RhD` | added | 2.84 | −86 / −109 / −122 | −86 | 15–23 | 7–25 | 7–25 |
| `TiD2_tet` | original | 2.19 | −93 / −111 / −120 | −88 | 17–23 | 11–25 | 11–25 |
| `TiD2` | original | 2.22 | −94 / −112 / −121 | −89 | 18–24 | 12–25 | 11–25 |
| `ZrD2` | original | 2.22 | −96 / −113 / −121 | −91 | 18–24 | 12–26 | 12–26 |
| `VD2` | added | 2.13 | −97 / −114 / −122 | −91 | 19–25 | 13–26 | 13–25 |
| `MgD2` | added | 2.48 | −94 / −114 / −124 | −92 | 10–27 | 7–27 | 7–27 |
| `LiBD4` | added | 1.96 | −102 / −117 / −122 | −94 | 15–27 | 12–27 | 12–27 |
| `ZrD15` | original | 2.39 | −103 / −120 / −129 | −97 | 23–27 | 16–27 | 16–27 |
| `YD2` | original | 2.60 | −103 / −121 / −131 | −98 | 23–27 | 16–27 | 16–27 |
| `AlD3` | added | 2.41 | −109 / −126 / −134 | −103 | 13–27 | 10–27 | 10–27 |

## How stable is the order?

The table counts pairs of crystals whose order holds in at least 95% of draws. The right column leaves out the six high-pressure phases.

| Assumption about screening | All 351 pairs settled | 210 low-pressure pairs settled |
| --- | ---: | ---: |
| Shared | 61% | 43% |
| Separate | 33% | 12% |
| Calibrated | 43% | 24% |

"Calibrated" draws each length from the range that reproduces the refined rates below (0.22 to 0.40 Å). Three things follow.

- **Settled.** `CeD9`, `LaD10` and `YD6` stay within the top 6 of 27 in 90% of draws under all three assumptions. Their mutual order is not settled.
- **Likely.** `FeD5`, `D3S` and cubic `AlD3_109GPa` come next, mixed with the three nickel–indium compounds.
- **Open.** The remaining places. `PdD` can fall anywhere from 5 to 23, and `MgD2` from 7 to 27.

Changing one shared screening length from 0.2 to 0.6 Å shifts the rates by 12 to 40 orders of magnitude, yet swaps only 27 of 351 pairs at the middle vibrational energy ([counts](order_changes.csv)). Most of the uncertainty in the order therefore comes from two other sources. Real crystals do not share one screening length, and the vibrational energy is poorly known. For `AlD3`, `MgD2` and `LiBD4` the vibrational range alone moves the rate by 28 to 61 orders.

## Can the inexpensive model be trusted?

Only for large differences. The project has [refined rates](../refined/README.md) for the seven original crystals. They use a calculated potential for each crystal instead of a trial screening length. The refined rates themselves are still provisional, because they change with the electronic grid.

| Crystal | Refined log₁₀ rate per pair | Refined order | Order here at 0.2 / 0.4 / 0.6 Å | Length that matches the refined rate (Å) |
| --- | ---: | ---: | --- | ---: |
| `ZrD2` | −99.3 | 1 | 5 / 5 / 5 | 0.23 |
| `TiD2_tet` | −99.5 | 2 | 3 / 3 / 3 | 0.25 |
| `TiD2` | −100.2 | 3 | 4 / 4 / 4 | 0.25 |
| `PdD` | −101.1 | 4 | 2 / 2 / 2 | 0.38 |
| `PdD075` | −102.9 | 5 | 1 / 1 / 1 | 0.40 |
| `ZrD15` | −105.3 | 6 | 7 / 6 / 6 | 0.22 |
| `YD2` | −106.2 | 7 | 6 / 7 / 7 | 0.23 |

| Screening length (Å) | Kendall correlation | Pairs in the same order | Mean offset | Scatter | Largest miss |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.2 | 0.05 | 11 of 21 | 10.2 | 9.3 | 15.6 |
| 0.3 | 0.14 | 12 of 21 | −1.5 | 7.4 | 12.7 |
| 0.4 | 0.14 | 12 of 21 | −10.1 | 5.8 | 10.1 |
| 0.5 | 0.14 | 12 of 21 | −16.1 | 4.6 | 7.9 |
| 0.6 | 0.14 | 12 of 21 | −20.3 | 3.6 | 6.2 |

The last three columns are in orders of magnitude, and the last two are taken after removing the mean offset. **The model puts 11 or 12 of the 21 pairs in the refined order, which is no better than a coin toss.** After removing a common offset it still misses single crystals by 6 to 16 orders. Differences below about 15 orders should be read as unresolved. The refined rates of these seven crystals span only 7 orders, so they are a hard test for ordering. They say nothing direct about the added structures, which have no refined calculation.

## Does anything beat the original seven?

The first three columns compare calibrated rates with the best refined rate of the original set, log₁₀ = −99.3 for `ZrD2`. The last column stays within the inexpensive model and uses separate lengths.

| Crystal | Median lead (orders) | 90% range | Faster than best refined | Faster than all seven in this model |
| --- | ---: | --- | ---: | ---: |
| `CeD9` | 27 | 24 to 32 | 100% | 100% |
| `LaD10` | 26 | 23 to 32 | 100% | 99% |
| `YD6` | 23 | 19 to 29 | 100% | 93% |
| `FeD5` | 18 | 12 to 26 | 100% | 81% |
| `D3S` | 14 | 7 to 23 | 100% | 66% |
| `AlD3_109GPa` | 13 | 5 to 22 | 100% | 61% |
| `NdNiInD` | 13 | 5 to 22 | 100% | 60% |
| `CeNiInD` | 11 | 3 to 21 | 100% | 55% |
| `LaNiInD` | 10 | 2 to 20 | 98% | 51% |
| `ZrV2D6` | 7 | −3 to 20 | 88% | 37% |
| `YD3` | 5 | −9 to 20 | 70% | 30% |
| `Th2AlD4` | 5 | −2 to 14 | 84% | 29% |
| `UD3` | 4 | −6 to 15 | 73% | 26% |
| `LaD3` | 1 | −10 to 14 | 56% | 20% |
| `K2ReD9` | 1 | −14 to 16 | 53% | 22% |
| `RhD` | −1 | −10 to 9 | 45% | 16% |
| `MgD2` | −8 | −32 to 15 | 33% | 12% |
| `VD2` | −9 | −16 to −0.4 | 4% | 4% |
| `LiBD4` | −12 | −27 to 3 | 11% | 5% |
| `AlD3` | −21 | −52 to 9 | 17% | 7% |

`CeD9`, `LaD10` and `YD6` lead by a median of 23 to 27 orders, which is more than the model's known error. Even at their least favourable settings they stay 15 to 21 orders above the best refined rate. This assumes that screening lengths of 0.2 to 0.6 Å also cover these phases, which nobody has checked. The three nickel–indium compounds lead by 10 to 13 orders. That is smaller than the largest miss above, so it is a lead worth testing and not a finding. Inside the inexpensive model they beat every original crystal in only 51 to 60% of draws, because that model rates palladium far higher than the refined calculation does when screening is strong.

## Distance from a useful rate

One watt per cm³ from D–D fusion needs about 1.7 × 10¹² events per second in each cm³, or between 3 × 10⁻¹² and 2 × 10⁻¹⁰ per second for each closest pair at these densities. The closest approach over all settings is `LaD10`, 52 orders short, followed by `CeD9` and `YD6` at 53. The best low-pressure entry is `YD3` at 59 orders short, and only at the lowest energy of its broad vibrational band. An isolated D₂ molecule has log₁₀ = −63.7 per second in the project's [independent calculation](../reference/molecule.json). Per pair, none of these lattices clearly beats plain deuterium gas in this model, and most are far slower.

The same comparison tests the model. Given the spacing and vibration of D₂, the inexpensive model returns the molecular rate at a length of 0.51 Å and stays within 4.3 orders over the whole range ([values](molecule.csv)).

## Which structures deserve a refined calculation?

1. **`LaNiInD`.** It has the best evidence of the low-pressure group: a measured 1.64 Å pair, a measured vibration of paired hydrogen and 13 atoms per cell. `NdNiInD` and `CeNiInD` are slightly tighter, but their 4f electrons make the calculation much harder, and `NdNiInD` has no vibrational data.
2. **`YD6` or `D3S`.** Small primitive cells (7 and 4 atoms) make them the cheapest test of whether short spacing helps as much as this model says. They need extreme pressure, so they are a check on the physics and not a candidate material.
3. **`VD2`.** Three atoms per primitive cell and the same structure type as cubic TiD₂ at a shorter spacing. It would show whether the refined method also responds to distance alone.

`Th2AlD4` (1.97 Å) would come next if a vibrational measurement were found.

## Checks

- The closest distance matches a published value for all nine added structures that have one. Seven others match a published metal–hydrogen distance.
- Volume rates of the seven originals agree with the [archived main study](../reference/thermal.csv) to rounding error in all 21 cases. Both use the same solver, so this checks the pair counting and not the physics.
- One random setting per crystal was solved again with 64 levels and half the radial step. The largest difference from the interpolated value is 0.033 in log₁₀, and the median is 0.003 ([values](checks.csv)).

## Files

| File | Content |
| --- | --- |
| [structures.csv](structures.csv) | Distances, occupancy, vibrational range and rates of all 27 crystals |
| [rates.csv](rates.csv) | The 675 solved settings |
| [stability.csv](stability.csv) | Rank ranges for three assumptions, per pair and per volume, with and without the high-pressure phases |
| [settled.csv](settled.csv) | Share of crystal pairs with a settled order |
| [order_changes.csv](order_changes.csv) | Swaps between screening lengths |
| [refined_match.csv](refined_match.csv), [refined_order.csv](refined_order.csv) | Comparison with the refined rates |
| [against_refined.csv](against_refined.csv) | Lead over the best refined rate |
| [molecule.csv](molecule.csv) | Comparison with an isolated D₂ molecule |
| [checks.csv](checks.csv) | Numerical checks |
