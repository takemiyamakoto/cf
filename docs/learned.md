# Searching settings with `kamotsu learn`

`cf.learned` runs a loop between two programs. `kamotsu learn`, the learner in the separate Makoto language project, proposes crystal and drive settings. `cf` calculates the fusion gain of each proposal. The new results go back to the learner, and the loop repeats.

**Every reported value is a `cf` calculation.** Predictions are stored next to the calculated values, and only to measure how wrong they were. The [results](../results/learned/README.md) compare this loop with five other search methods that used the same number of `cf` calculations.

The calculated gains are far below 1 everywhere in the search range. This is a test of search methods on a simplified model. It is not evidence that any material produces energy.

## The loop

1. Score 24 settings from a Sobol sequence, which spreads points evenly over the search range.
2. Write all valid scores to a table of integers. The learner reads only integers, so distance is stored in units of 0.001 Å, vibrational energy in 0.1 meV, and so on. Cost is −100 × log₁₀(gain).
3. Fit three kinds of function with `kamotsu learn --examples`.
4. Choose the function that best predicted the last two rounds of proposals.
5. Ask `kamotsu learn --minimize` for the best setting in the whole range, and in boxes with 1/2, 1/4 and 1/8 of its width around the best result so far.
6. If a proposal repeats an earlier setting, replace it with a random unused one from the same box.
7. Score the four settings with `cf`, save them, and go back to step 2.

The `source` column in the results says where each setting came from: `initial`, `model`, `random` for a replaced repeat, or `fallback` when the learner's minimizer failed.

The learner cannot call Python, which is why the table is needed.

## What is searched

| Setting | Range | Grid step |
| --- | --- | --- |
| Distance between the deuterons | 1.6–2.9 Å | 0.001 Å |
| Vibrational quantum | 25–160 meV | 0.1 meV |
| Screening length | 0.2–0.6 Å | 0.001 Å |
| Drive coupling | 0.001–0.25 | 0.001 |
| Phase of the second pulse | 0–359° | 1° |
| Temperature | 1–600 K | 1 K |
| Drive detuning | −0.3 to 0.3 | 0.001 |

These ranges are assumptions. The nearest deuterium pair in this project's original [crystal set](crystals.md) is 2.195 Å apart, or 2.15 Å in a cell squeezed by 2%. The [hydrides added later](hydrides.md) include seven with closer pairs than the 1.6 Å limit, down to 1.11 Å, and this search does not cover those distances. The ranges also treat every combination as possible. A real crystal fixes the first three values together. Use `--bounds` for a narrower search.

## The objective

The score is log₁₀ of the fusion energy **added by the drive**, divided by the work the drive does:

$$
\log_{10}\frac{(3.65\ \mathrm{MeV})\,(B-B_\mathrm{passive})}{E_\mathrm{in}}
$$

$B$ is the expected number of reactions with the drive and $B_\mathrm{passive}$ the number without it, over the same time. This is the background subtraction already described in the [dynamics notes](dynamics.md#energy-accounting).

The ordinary gain uses $B$ without the subtraction, and it can be gamed. A few reactions happen with no drive at all. As the drive gets weaker the work goes to zero but those reactions remain, so the ratio grows without limit. This example uses 1.6 Å, 160 meV, 0.2 Å screening and 300 K:

| Coupling | log₁₀ ordinary gain | log₁₀ added gain |
| ---: | ---: | ---: |
| 0.25 | −76.99 | −76.99 |
| 0.04 | −87.58 | −87.59 |
| 0.01 | −88.07 | −88.52 |
| 0.001 | −86.26 | −88.45 |
| 0.0001 | −84.26 | −87.86 |

The ordinary gain improves by nearly four decades between couplings 0.01 and 0.0001, although the drive is doing almost nothing. The added gain changes by less than one.

The added gain is not perfectly safe either. From 0.001 to 0.0001 it rises by 0.6, because the change in reactions shrinks more slowly than the work, and it would keep rising for even weaker drives. The search range therefore stops at 0.001, where strong drives still score better. The tables list both values.

## Failed calculations

A failure is recorded with its reason and has no score. It still uses one evaluation.

| Problem | What happens |
| --- | --- |
| The force is too strong for the time step | Repeat with 80, 160, then 320 steps per cycle. Fail if that is not enough |
| More than 1% of the contact comes from the highest vibrational states | Repeat with 64, then 96 states. Fail if that is not enough |
| The drive lowers the number of reactions | Marked invalid, since the added energy is negative |
| The change is below 10⁻⁸ decades | Marked invalid, since rounding errors could dominate |
| Any other numerical error | Marked invalid, with the message |

The learner and the quadratic model never see failed points. The SciPy methods need a number, so they receive −200, which is worse than any calculated score.

## The learner

| Kind of function | Used | Notes on the tested binary (built 24 December 2026) |
| --- | --- | --- |
| `affine` | Yes | A weighted sum. Works from the first round |
| `relu` | Yes | A weighted sum with one bend. Works from the first round |
| `polynomial` | Yes | All squares and products. For seven settings it crashed with 44 rows or fewer and worked with 46 or more. The loop continues with the other two after a crash |
| `tree`, `geometry` | No | Predictions are flat steps, and held-out errors were larger in a trial |
| `deep` | No | No more accurate than `relu` in a trial, and slower |
| `boosted` | No | **Not in this binary.** It was added to the Makoto source on 26 December. The command stops with a usage message |

`polynomial` belongs to a separate exact-integer learner. Writing the table's numbers as quoted strings selects it.

Some options cause trouble in this binary, so the wrapper avoids them:

- `--optimize accuracy` picks a larger `relu` function whose proof did not finish in 90 seconds. It also crashes the polynomial learner.
- A wide `--max-error` makes the exact learner stop at a poor formula. The wrapper asks for zero error, reads the smallest error the learner says it reached, then allows exactly that.
- `--minimize` took over 80 seconds on one polynomial with 1,024 calls, on a busy computer. The loop uses 256, which took about a second.

The learner usually sets some rows aside to test each fit. With a small table the polynomial learner can need every row, and then it reports no such test. `fits.csv` records that as `none` in the `holdout_error` column. A blank cell means the fit failed or the run predates that column. The loop does not use this number to choose a function.

The learner also checks a proof for each function. That proof covers the generated code and its fit to the rows in the table. **It gives no guarantee about settings outside the table.**

## The comparison

Each method starts from the same 24 settings for a given seed. Only distinct settings count, so a method pays nothing for repeating itself.

| Method | How it chooses |
| --- | --- |
| `learn` | The loop above |
| `quadratic` | The same loop and boxes, with a ridge-regression quadratic in NumPy in place of the learner |
| `boxes` | The same boxes with random points and no model. It shows what the boxes achieve alone |
| `sobol` | More points from the same Sobol sequence |
| `evolution` | SciPy differential evolution, starting from the 24 settings |
| `cobyqa` | SciPy COBYQA, starting from the best of the 24 and restarting from the next best |

The box sizes, batch size and selection rule were fixed before the reported runs and were not tuned on them. A short trial with seed 99, which is not reported, was used to find errors and to set the 256-call limit. The kinds of function were chosen using an earlier trial table with a different score.

## Run it

Set `CF_KAMOTSU` to the learner binary, or pass `--kamotsu`. The binary must have the `learn` command.

```sh
export CF_KAMOTSU=/path/to/kamotsu
python -m cf.learned search --seeds 0 --budget 96 --jobs 2 --out run/learned
```

| Option | Meaning |
| --- | --- |
| `--methods` | One or more methods from the table above, or `all`. The default is `learn` |
| `--seeds` | One or more starting designs |
| `--budget` | `cf` calculations per method and seed |
| `--initial` | How many of those are the shared starting settings |
| `--bounds` | JSON text or a file, such as `'{"distance_a": [2.1, 2.9]}'` |
| `--jobs` | Worker processes. Several seeds run side by side. With one seed, each batch is split |
| `--timeout` | Seconds allowed for one call to the learner |

**To resume, run the same command again.** Each score is saved when it finishes. A larger `--budget` extends a finished run. The command refuses to continue a directory that was made with different settings or a different learner binary. Scores from an older version of the calculation are ignored.

To repeat the whole comparison:

```sh
python -m cf.learned search --methods all --seeds 0 1 2 3 4 5 --budget 72 --jobs 2 --out run/learned
python -m cf.learned check --rows 24 48 72 --jobs 2 --out run/learned
python -m cf.learned report --out run/learned --results results/learned
```

`check` measures prediction errors on 64 settings that no method used for fitting. It also recalculates each method's best setting with finer numerical steps, and moves each setting of the overall best point across its range. The comparison methods need SciPy 1.15 or newer.

The tests use a small stand-in for the learner. One test runs the real binary and is skipped when there is none.

```sh
python -m pytest tests/test_learned.py
```

The code is in its own subpackage because `cf.refined_replay` fingerprints the source files directly inside `src/cf`. Changing the search therefore keeps cached rates valid.
