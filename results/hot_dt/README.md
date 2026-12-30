# Does gain survive paying for hot electrons?

**Yes in a clean, confined D–T plasma. No in the metal and fuel mixture of a crystal.** Gain is fusion power divided by external heating power absorbed by the plasma. It leaves out power-plant losses.

![Least confinement for gain 1 by electron temperature, and the metal each plasma can tolerate](hot_dt.png)

| Plasma at gain 1 | Least $n_e\tau_E$ (s/m³) | Electrons, ions (keV) |
| --- | ---: | ---: |
| No beam, equal temperatures | 2.5 × 10¹⁹ | 25.7, 25.7 |
| No beam, ions free to be hotter | 1.75 × 10¹⁹ | 11.0, 28.0 |
| Beam, one confinement time for all energy | 1.58 × 10¹⁹ | 10.5, 19.2 |
| Beam, fast ions never lost | 0.31 × 10¹⁹ | 5.8, 4.8 |

**The beam lowers the requirement by 10%** when fast ions leave as quickly as heat. The last row needs fast ions held about eight times longer than thermal energy.

**At gain 1, only 0.32 of the electricity used comes back**, assuming 40% conversion and 40% heating efficiency. Break-even needs gain 5.25.

**TiD₂ holds about 5 times too much metal, ZrD₂ about 16 times and PdD about 40 times**, even with unlimited confinement and D–T fuel. These figures include line radiation. The bremsstrahlung-only limits are looser, but every crystal still fails.

The model is uniform and optimistic. For the same gain, measured tokamak shots had 2 to 5 times its least $n_e\tau_E$. See the [method, limits and checks](../../docs/hot_dt.md).

## Files

* [confinement.csv](confinement.csv): least $n_e\tau_E$ by electron temperature, with the plasma state at each point
* [coulomb.csv](coulomb.csv): effect of the Coulomb logarithm
* [sensitivity.csv](sensitivity.csv): effect of each other assumption
* [metals.csv](metals.csv): metal limits and crystal gains with unlimited confinement
* [metal_confinement.csv](metal_confinement.csv): metal limits at finite confinement
* [tokamaks.csv](tokamaks.csv): comparison with published shots
* [summary.json](summary.json): minima, ignition checks and electricity

```bash
python -m cf.energy.hot --out results/hot_dt
```
