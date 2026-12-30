# Can Makoto Learn find a plasma that returns its heating energy?

**Yes, in the model, but it is not the best tool for the job.** In hot deuterium–tritium plasma, every run found settings that give a gain of 1. Runs using [Makoto Learn](https://makoto-lang.org/makoto-learn/) ended about as close to the optimum as runs taking random steps. An ordinary quadratic fit came slightly closer, and the project's [direct search](../../docs/hot_dt.md) beats all of them.

![Least density times confinement time found by each method against the number of states scored](progress.png)

Gain is fusion power divided by external heating power. The score is the electron density times confinement time, $n_e\tau_E$, needed for a gain of 1. Lower is easier. The direct optimum is 1.58 × 10¹⁹ s/m³.

| Method | Median above optimum | Best and worst run | Runs |
| --- | ---: | ---: | ---: |
| Quadratic fit | 7% | 3% to 9% | 6 |
| Random steps | 9% | 7% to 15% | 6 |
| Makoto Learn | 11% | 6% to 27% | 6 |

Each run scores 95 plasma states and starts from the same 32 as the other methods with its seed. Seed by seed, Makoto Learn beat random steps in 3 of 6 and the quadratic fit in 1 of 6. **Six seeds are too few to rank methods this close together.**

The best state Makoto Learn reached needs 1.68 × 10¹⁹ s/m³, with electrons at 13.1 keV.

These are calculations for an ideal, uniform plasma. For the same gain, measured tokamak shots had [2 to 5 times](../../docs/hot_dt.md#comparison-with-tokamaks) the model's least $n_e\tau_E$. Nothing here applies to deuterium in crystals. See the [method and limits](../../docs/plasma_search.md).

## Files

* [runs.csv](runs.csv): the best allowed state of each run, and the direct optimum
* [states.csv](states.csv): all 1,710 scored states in order
