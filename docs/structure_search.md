# Searching for structures with Makoto Learn

Every crystal in this project fails for the same first reason: the nuclei stay too far apart. This study turns the question around. Fix the spacing of one deuteron pair, then ask which structure makes that spacing cheapest. [The results](../results/structure_search/README.md) give the numbers.

## Why the spacing is fixed

A search that only shortens the D–D distance has a useless answer: put the nuclei on top of each other. Nature charges for that in energy. Fixing the spacing and minimizing the energy gives the price, and it cannot be fooled by an impossible cell.

It also gives a limit. At each spacing, no structure in the searched family costs less than the best one. A pair with a given energy therefore cannot tunnel more easily in any of them than along the curve of best structures. This holds as far as the search found the true minimum, and for motion along the pair axis alone.

## The structures

Each cell is body-centred tetragonal and holds one metal atom and one deuteron pair. Five numbers can change. Without a metal only the volume and shape matter.

| Variable | Standard box | Wide box | Step |
| --- | --- | --- | --- |
| Volume | from strong compression to well beyond the hydride volume | down to 7–9 Å³ | 0.2 Å³ |
| Shape c/a, where 1 is bcc and √2 is fcc | 0.70–2.30 | 0.50–3.10 | 0.02 |
| Pair centre x, y, z | 0–0.5 of each cell edge, which covers every distinct position | same | 0.02 |

The metals are Pd, Ti, Zr and Y, the four with [pinned potentials](../src/cf/qe.py) in this project. The pair points along c. Cells with a metal closer than 0.9 Å to a deuteron, two metals closer than 1.9 Å or a second deuteron closer than the chosen spacing are rejected before any calculation.

The exact limits are in [`run.py`](../src/cf/search/run.py), and each [search record](../results/structure_search/searches) stores its own box and says whether the best cell ended at a limit of volume or shape. A first round at 200 GPa did end at limits, which is why the wide box exists.

## What Makoto Learn does

Makoto is a programming language whose Learn tools include a budgeted minimizer for integer inputs. It proposes a structure, receives its cost as an integer and uses all earlier answers to choose the next one. [A small bridge](../src/cf/search/bridge.rs) compiles the unmodified `minimize.rs` from a local checkout and exchanges one line per structure with Python. [The digests](../results/structure_search/learn.json) identify the source used.

The cost is the enthalpy of the cell in meV, from `pw.x` with the PBE functional. Only calculated energies can win. The minimizer's own predictions choose what to try next and never enter a result.

## From energy to fusion rate

The structure's saving at spacing $s$ is

$$
S(s) = \bigl[E_{\mathrm{D_2}}(s) + E_{\mathrm{metal}}\bigr] - E_{\mathrm{cell}}(s).
$$

All three energies use the same functional and potentials, so errors at short range that the crystal shares with the molecule cancel. The pair energy in the best structure is the [accurate D₂ curve](molecule.md) minus $S$. The [rate estimate](../src/cf/search/closeness.py) follows the regular wave out through the Coulomb barrier to the turning point, as in the [pair model](pair.md), and gives it the normalization of a well 0.74 Å wide. For free D₂ it returns 10⁻⁶³·⁸ per second against 10⁻⁶³·⁷ from the full solution.

"Energy per pair" counts from metal and deuterium gas at rest. It includes motion and any energy stored in the structure.

## Search stages

1. **Standard box.** 40 calls for each metal, spacing and pressure, and 100 calls for the metals at 0.35 Å without pressure.
2. **Wide box.** 40 calls wherever the standard box was too tight.
3. **Zoom.** 60 calls with finer steps around the best cell known so far, at 0.35 Å. A second zoom followed at 200 GPa.

The result for each case is the lowest enthalpy of *all* cells calculated at that spacing, from any stage and from the random baseline. A search at one pressure also supplies candidates for the other.

An early version left the pressure energy out of the starting cost, so nearly every compressed cell hit the cost cap and the minimizer could not rank them. Those runs were discarded and repeated. A [test](../tests/test_structure_search.py) covers the case.

## What is left out

- One pair and one metal atom per cell. Larger cells, mixed metals, defects and other elements were not searched.
- A finite number of calls. Neither the minimizer nor the checks prove that the lowest energy was found.
- The metal follows the pair instantly. Real metal atoms are slower, so real structures save less.
- Magnetism, and electrons out of equilibrium.

## Reproduction

Needs `rustc`, a Makoto checkout beside this repository or at `$MAKOTO_ROOT`, `pw.x` and the pinned potentials.

```sh
A=(--pw path/to/pw.x --pseudo path/to/pseudo)
python -m cf.search.reference $A
python -m cf.search.run $A --hosts Pd Ti Zr Y none --pressures 0 200 --budget 40
python -m cf.search.run $A --spacings 0.35 --budget 100
python -m cf.search.run $A --hosts Pd Ti Zr Y none --pressures 200 --budget 40 --box wide
python -m cf.search.run $A --spacings 0.75 --budget 40 --box wide
python -m cf.search.check random $A --budget 40
python -m cf.search.check random $A --budget 100
python -m cf.search.run $A --spacings 0.35 --pressures 0 200 --budget 60 --box zoom
python -m cf.search.run $A --spacings 0.35 --pressures 200 --budget 60 --box zoom
for kind in profile strict turned; do python -m cf.search.check $kind $A; done
python -m cf.search.report
```

The commands use zsh or bash 4 array syntax. In bash write `"${A[@]}"`.

Each energy is saved when it finishes. Running a command again reuses the saved values, and a larger `--budget` continues the same search.
