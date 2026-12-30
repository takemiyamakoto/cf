# Searching hot plasma with Makoto Learn

[`cf.energy.plasma_search`](../src/cf/energy/plasma_search.py) lets [Makoto Learn](https://makoto-lang.org/makoto-learn/) choose the settings of a hot deuterium–tritium plasma. The [power balance](hot_dt.md) scores every choice. We picked this problem because a gain of 1 is possible in it and because the answer is already known. The [crystals](breakeven.md) offer neither.

**Every run found a state with gain 1. Makoto Learn did no better than random steps** at the same number of scored states. The [results](../results/plasma_search/README.md) have the figure and tables.

## The problem

Find the least electron density times confinement time, $n_e\tau_E$, at which fusion power equals external heating power. One confinement time covers heat and fast beam ions.

| Setting | Range | Spacing |
| --- | --- | --- |
| Electron temperature | 3 to 40 keV | logarithmic |
| Ion temperature | 3 to 60 keV | logarithmic |
| Beam energy | 60 to 400 keV | logarithmic |
| Beam ions per electron | 0.002 to 0.45 | even |
| Deuterium share of the thermal fuel | 0.02 to 0.60 | even |

Each range has 1,000 steps, because the learner reads integers.

## Scoring a state

The fast-ion loss depends on the confinement time, so $n_e\tau_E$ appears on both sides of the power balance. We solve for it. The requirement without fast-ion loss is a lower bound and starts the search for the solution.

A state is **allowed** only if both conditions hold.

* Neither electrons nor ions need cooling. Auxiliary heating may be zero but not negative.
* The fuel mix can hold the deuterium that the beam leaves behind.

The models see an integer cost of 100 for each factor of ten in $n_e\tau_E$, plus a penalty for a broken condition. A state that breaks one can guide the search but never counts as a result. A state that no confinement time can hold gets the worst cost and is not shown to the models.

## The loop

1. Score 32 spread-out states. All methods with the same seed share them.
2. Put a box around the lowest-cost state. Give the model up to 36 of the nearest states.
3. Score its two proposals and one random state in the box. If a proposal is missing or repeated, take another random state.
4. Widen the box after an improvement and shrink it otherwise. Start wide again when it gets very small.
5. Stop at 95 states.

| Method | Proposals |
| --- | --- |
| Makoto Learn | `kamotsu learn` fits a `polynomial` and an `affine` model. `kamotsu learn --minimize` then searches each one. |
| Quadratic fit | Least squares with all squares and products, once on 36 states and once on 24. The best of 4,000 random points is proposed. |
| Random steps | None. All three states are random. |

The calls to the learner use the wrapper from the [crystal search](learned.md). Its proof covers the generated integer function. It does not show that the function describes a plasma.

**A predicted value is never reported.** Every number in the tables comes from the power balance.

## What the comparison shows

* **Makoto Learn proposes useful states.** Five of its six final states came from its models. The sixth came from the random state in each round.
* **It has no clear advantage.** Its median ended 11% above the optimum, against 9% for random steps and 7% for the quadratic fit. The runs of all three methods overlap.
* **The direct search is better.** It lands on the optimum and builds about 700 plasma states. A run here builds about 1,000, because solving for $n_e\tau_E$ takes about 11 per score. The direct search has help, though. It can use slopes, and it starts from guesses chosen for this problem.
* **Eight of 252 learner attempts failed**, including any timeouts. Random states took their place. A busy machine causes more timeouts, so a repeated run can differ.

This is one smooth problem with five settings. It says little about problems with many settings, or problems that need an exact integer formula with a proof.

## Limits

The [limits of the power balance](hot_dt.md#what-could-change-the-conclusion) all apply. It is a uniform, steady, clean plasma without synchrotron radiation. For the same gain, measured tokamak shots had 2 to 5 times its least $n_e\tau_E$. A gain of 1 leaves out the losses of a power plant, which would need a [gain of about 5](hot_dt.md#electricity) to return its electricity.

Finding good settings is not the hard part of fusion. Building a machine that holds such a plasma is.

## Reproduction

`kamotsu` needs the `learn` command. Pass its path with `--kamotsu`, or set `CF_KAMOTSU`.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.energy.plasma_search --out results/plasma_search --jobs 2
python -m pytest -q tests/test_energy_plasma_search.py
```

Finished runs stay in `run/plasma_search` and are reused. Use `--methods quadratic random` without the learner.

The [tests](../tests/test_energy_plasma_search.py) check the score against the direct optimum, the gain of 1 in allowed states, the single solution for $n_e\tau_E$, the equal budgets and the published table.
