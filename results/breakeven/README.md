# Distance from break-even

**No crystal calculation is close.** The best standard pulse has a gain of 3.3 × 10⁻¹⁰⁰, where 1 is break-even. A 2025 laser experiment reached 4.1, counting only the laser light on its target. The [write-up](../../docs/breakeven.md) explains the gap and what would close it.

![Gain of ten routes on a logarithmic scale, with break-even marked](gap.png)

[gap.csv](gap.csv) holds every number in the write-up. An empty unit means a plain ratio. The `evidence` column says how each value is known.

| Evidence | Meaning |
| --- | --- |
| measured | Reported by the linked experiment |
| inferred from a measurement | A measured value combined with a stated assumption |
| calculated | Output of the named function, with the model's errors |
| limit | Upper limit on gain, or the lowest energy that allows a gain of 1, given measured cross sections and free nuclei |
| conditional limit | Upper limit for the tested crystals and pulses only |

Rows starting with `sweep_` belong to the drive sweep. `top_level_share` is the largest share of the rate carried by the top eighth of the vibrational levels. A share near 1 means the run needed more levels.

Rebuild both files from the repository root with

```sh
python -m cf.energy.gap --out results/breakeven --jobs 2
```
