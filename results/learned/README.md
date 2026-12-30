# Does `kamotsu learn` find better settings?

**The loop works, but it found no useful new setting.** `kamotsu learn` proposed crystal and drive settings, `cf` calculated each one, and the results went back to the learner. After 72 calculations it tied with a standard SciPy optimizer.

The best score is **10⁻⁶⁸·⁹**. That is the fusion energy added by the drive, divided by the work the drive does, in this simplified model. A value of 1 would mean equal energy. Nothing here suggests that a material can produce energy.

![Best score against number of calculations for six search methods, and the final score of each seed](progress.png)

## Comparison

Each method started from the same 24 settings per seed and stopped after 72 `cf` calculations. There were six seeds. Scores are log₁₀, so a difference of 1 is a factor of 10. All of them were calculated by `cf`. None is a prediction.

| Method | Median final score | Worst seed | Best seed | Calculations to get within a factor of 10 of the best (median) |
| --- | ---: | ---: | ---: | ---: |
| **`kamotsu learn`** | **−68.93** | −69.13 | −68.93 | 27 |
| SciPy COBYQA | −68.93 | −69.10 | −68.93 | 41 |
| Quadratic model | −69.13 | −69.32 | −68.93 | 27 |
| Same boxes, no model | −72.11 | −73.73 | −69.99 | Never |
| SciPy evolution | −74.40 | −77.31 | −71.92 | Never |
| Sobol samples | −75.24 | −77.17 | −71.88 | Never |

- **Against COBYQA: a tie on the final score.** Each won one seed and four were equal. `learn` got close sooner, after a median of 27 calculations instead of 41.
- **Against the quadratic model: slightly ahead.** `learn` won five seeds and tied one, but the median lead is only 0.19, a factor of 1.5. With six seeds this could be chance (sign test, p = 0.06). Both got close equally fast.
- **Against methods without a model of the scores: clearly ahead**, by factors of 1,000 or more in the median.

The search problem turned out to be easy. In the first round the learner used its simplest function, a weighted sum. Its first proposal was within a factor of 100 of the best score in all six seeds, and in two of them it was already the final answer.

## The best setting

| Setting | Best value | Limit of the search range? |
| --- | ---: | --- |
| Distance | 1.6 Å | Yes, lowest |
| Vibrational quantum | 25 meV | Yes, lowest |
| Screening length | 0.2 Å | Yes, lowest |
| Drive coupling | 0.25 | Yes, highest |
| Temperature | 600 K | Yes, highest |
| Detuning | −0.3 | Yes, lowest |
| Pulse phase | 317° | No, but it changes the score by only 0.002 |

**Six of the seven settings are at a limit that we chose.** The search shows which way the model improves. It does not identify a real structure. The search treats distance, vibration and screening as free choices, but a real crystal fixes all three together.

Some real crystals do have pairs this close. Of the [hydrides ranked separately](../hydrides/README.md), seven have a closest distance below 1.6 Å, so they lie outside this search. Six of them were measured or calculated at 100 GPa or more, and `NdNiInD` is the only one at normal pressure. None has a central vibrational energy as low as 25 meV. The lowest is 37 meV.

COBYQA found this exact point. The learner's best differs only in the phase (337°) and scores 0.0001 lower.

[Moving one setting at a time](scan.csv) from this point shows what matters most. Screening dominates: going from 0.20 to 0.25 Å costs a factor of about 7 million. Going from 1.6 to 2.25 Å costs a factor of 28. The scan cannot rule out a better combination elsewhere in the range.

Repeating the best setting of each method with [finer numerical steps](best.csv) changed the scores by less than 0.0005. That checks the arithmetic, not whether the model describes a real crystal.

## Why the ordinary gain was not used

The ordinary gain also counts reactions that would happen with no drive. At the best setting, reducing the coupling from 0.25 to 0.001 raises the ordinary gain from 10⁻⁶⁸·⁷ to 10⁻⁶⁴·³, because the work almost vanishes. The gain added by the drive gets slightly worse, from 10⁻⁶⁸·⁹ to 10⁻⁶⁹·¹. An earlier trial's best value of about 10⁻⁶⁵ came from this effect. The [method notes](../../docs/learned.md#the-objective) explain the choice, and the tables list both values.

## How accurate were the predictions?

Errors below are in powers of ten, on 64 settings that were never used for fitting. Each value is the median over six seeds of the mean error.

| Model | 24 rows | 48 rows | 72 rows |
| --- | ---: | ---: | ---: |
| `learn`, weighted sum (`affine`) | 5.5 | 5.4 | 5.6 |
| `learn`, one bend (`relu`) | 3.6 | 3.3 | 3.4 |
| `learn`, quadratic (`polynomial`) | Crashed | 2.6 | 1.6 |
| Quadratic model in NumPy | 5.0 | 2.4 | 1.6 |
| Always predict the average | 14.9 | 14.9 | 14.9 |

With 24 rows, `relu` was the most accurate. With 72 rows, the learner's quadratic matched the NumPy one. Even then a typical prediction is wrong by a factor of about 40, which is why every proposal is recalculated.

Inside the loop, the learner's own proposals were off by a median of 2.1 powers of ten, against 1.0 for the NumPy quadratic. Half of the learner's 288 proposals repeated an earlier setting and were replaced by random points nearby. Replaying all 72 learner rounds from the saved scores gave the same proposals each time.

## Limits of this test

- Six seeds is a small sample. Eight were planned. The number was cut to six because the computer was overloaded, while the first two seeds were finishing and before any others had started.
- The result applies to this score and these ranges. On a problem whose best point is not in a corner, the ranking could differ.
- The learner's build has known faults, listed in the [method notes](../../docs/learned.md#the-learner). A newer build has a `boosted` option that was not tested.
- Of the 2,592 evaluations, two were invalid because the drive lowered the number of reactions. They were not scored.

## Files

| File | Contents |
| --- | --- |
| [summary.csv](summary.csv) | The comparison table with more digits |
| [evaluations.csv](evaluations.csv) | Every setting in order, with the prediction, if any, and the `cf` result |
| [fits.csv](fits.csv) | Every attempt to fit a function, including crashes |
| [heldout.csv](heldout.csv) | Prediction errors for each seed |
| [best.csv](best.csv) | Best setting of each method, repeated with finer steps |
| [scan.csv](scan.csv) | One setting at a time, moved across its range |
| [settings.json](settings.json) | Search ranges in grid steps, loop settings and the learner's fingerprint |

In the tables, `gain` is log₁₀ of the energy added by the drive per unit of work, and `gross_gain` is the ordinary gain. In `fits.csv`, `holdout_error` is blank for seeds 0 and 1 and part of seed 2, which ran before that column was added. The [method notes](../../docs/learned.md) have the commands to repeat the comparison.
