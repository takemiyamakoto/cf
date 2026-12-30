# Required distance and screening

**The pair model needs deuterons about 0.07 to 0.08 Å apart for 1 W/cm³ with no drive.** The closest pair we found in a metal hydride is 1.56 Å apart at normal pressure and 1.11 Å at 100 GPa. Everything in these tables except the published distances is model output, and none of it shows that a material produces energy. The [write-up](../../docs/required.md) explains the tests and where the model stops being valid.

![Largest passing distance against screening length for five vibration energies](required.png)

| File | Contents |
| --- | --- |
| [crossings.csv](crossings.csv) | The largest distance that passes each test, for nine vibration settings and eight screening lengths |
| [materials.csv](materials.csv) | Both tests at the real distances of ten crystals, one short-distance hydride and D₂ |
| [needs.csv](needs.csv) | The distance or screening length each of those pairs would need |
| [weak_drive.csv](weak_drive.csv) | Three ways to define gain as the drive weakens |
| [sensitivity.csv](sensitivity.csv) | How phase, drive strength, damping, temperature and pair density move the answer |
| [checks.csv](checks.csv) | Finer grids, more levels, shorter steps and a second solver at 16 points |
| [summary.json](summary.json) | Fixed assumptions and the comparison with archived crystal rates |

## Reading the columns

**Tests.** `power` means 1 W/cm³ at 300 K with no drive. `drive` means that the extra fusion energy repays the drive work. `power_margin` and `drive_margin` count powers of ten above each threshold, so negative values fall short.

**Three gains in `weak_drive.csv`.** `log10_total_gain` divides every fusion in the window by the work, including those that need no drive. `window_gain` keeps only the extra ones, for one direction of the force. `log10_drive_gain` counts extra fusions until the pair has relaxed and averages both directions. Only the last one decides break-even.

**Other rows in `crossings.csv`.** `scope_limit` is the smallest distance where the model still describes its input pair. `solver_limit` is 0.3 Å, the shortest distance that `pair.solve` accepts.

**Vibration and screening.** `quantum_mev` is in meV, and `bond` marks a well that stiffens as a shrinking D₂ bond would. `screening_a` is in Å, with `inf` for no screening and `0.0` for no repulsion. In `needs.csv` a required length of `0.0` means shorter than 0.001 Å, and an empty one means that no screening is enough.

**Trust flags.** `scope` is `outside` when the solved vibration exceeds the stated one by more than 25%. Do not read those rows as predictions. `solver` is `extended` for inputs that `pair.solve` would reject. `top_level_share` is the part of the rate carried by the highest eighth of the levels, and `log10_events` is the expected number of fusions per pair in one window.

**Assumed vibrations.** `quantum_basis` says how each vibration energy in `materials.csv` is known. The two hydride rows use assumed values.

Rebuild everything from the repository root with

```sh
python -m cf.required.study --jobs 2
python -m cf.required.figure
```
