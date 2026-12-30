# The 3D viewer

[viewer.html](viewer.html) plays the calculated motion of a deuteron pair inside each crystal. It is one file with no libraries or network requests. Download it and open it in a browser that supports WebGL 2.

Drag to rotate. Scroll or pinch to zoom. With the picture focused, the arrow keys rotate, plus and minus zoom and the space bar plays or pauses. If your system asks for reduced motion, the page opens paused.

## What is calculated

**Driven pair.** Each of the 39 crystal paths uses its latest electronic surface, with a 6³ momentum mesh and the finest inner quadrature. For each of the four pulse phases, the exporter repeats the split-step evolution in [`cf.dynamics`](../src/cf/dynamics.py) and records the probability of every separation at 201 times. The spacing, pulse force and length of the cloud all come from this history. The rate, work and energy return come from the [driven table](../results/refined/driven.csv) for the largest nuclear basis.

**Motion of every other atom.** [`cf.viewer.lattice`](../src/cf/viewer/lattice.py) moves one atom at a time, asks Quantum ESPRESSO for the forces and finds the vibrations of the whole crystal. Each vibration has its quantum size at 300 K, including the motion that remains at absolute zero. The picture adds them with random phases, so it shows one possible history. Averaged over those phases, the drawn movement matches the calculated spread to within 5%. The atoms and the pulses share one clock.

**Width of the pair clouds.** The pair model gives only the separation. The same lattice calculation supplies the sideways motion of each deuteron and the motion the two share.

**Electron shells.** The shells join points with 0.24, 0.50 and 1.15 electrons per Å³. The density is the self-consistent valence density, including the outer core electrons of the metal.

**Explanation of the idea.** The section "How would this crystal make power?" takes its distances, work and energy return from the selected run. The number of pairs for each fusion comes from the archive. One fusion counts as 3.65 MeV, the average of the two reactions. The [break-even study](breakeven.md) compares the crystals with other routes to fusion.

**Group pattern.** This shows the displacement pattern with the largest nearest-pair stretch from the [wave search](waves.md). It is a geometric result. It has no frequency, amplitude, energy or fusion rate.

## What is only drawn

- Balls and sticks are visual aids. Real nuclei are tens of thousands of times smaller. In the close view, atoms in front of the pair are cut away.
- The dots in a cloud drift slowly. The cloud has the calculated shape at every moment, and the path of a dot carries no information.
- The shells are calculated with every atom at rest. The page carries them along with the nearest atoms.
- All movement is drawn at true size by default. **5×** and **10×** enlarge only the movement caused by the pulses. The printed distances are never enlarged.
- The arrows show the direction and relative strength of the push.
- The speed and size of the group pattern are arbitrary.

## How good is the lattice calculation?

The vibrations are used only for this picture. They do not enter any published rate.

**Titanium, zirconium and yttrium.** The pair vibration follows from the new forces with every other atom held still. It agrees with the pair model within 0.8% on all 33 paths, although the two use separate electronic calculations.

**Palladium.** The well around deuterium there is far from harmonic. It is stiff toward the palladium atoms and soft toward the neighboring deuterium. The calculation therefore adds a shorter step and a diagonal step, then averages the spring constants over the cloud they produce. An exact solution for one deuteron in the fitted well of unstrained PdD gives the same spread to within about 1%. The pair model moves only along the soft direction, so its cloud is longer than this calculation alone would give. In unstrained PdD the distance between the deuterons spreads by 0.30 Å in the pair model and 0.22 Å here. The [lattice archive](../results/lattice/README.md) lists all six palladium paths.

The main limits are the 4³ momentum mesh, one conventional cell, rigid lattice constants and the omitted coupling between separate vibrations. One cell gives only the sum of the springs to repeated copies of an atom. The code shares that sum among the nearest copies.

## Rebuild the page

```sh
python -m cf.viewer --out docs/viewer.html --jobs 4
```

The build stops if a pulse duration or work value differs from the archive by more than one part in a million, if the replayed state differs from `cf.dynamics.propagate`, or if an archived lattice input differs from the one the code would write. Each cloud is stored as 17 quantiles of the separation, from a probability of 0.0001 to 0.9999. The page interpolates between them and between recorded times. Rounding changes a shift by less than 0.0004 Å.

The [lattice archive](../results/lattice/README.md) holds the inputs, logs and results of all 174 electronic calculations. To repeat them, use Quantum ESPRESSO 7.6 and the pseudopotentials named in [`cf.qe`](../src/cf/qe.py):

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.viewer.lattice --pseudo path/to/pseudo --work run/lattice --out results/lattice --jobs 8
```

The code is in its own subpackage because `cf.refined_replay` fingerprints the source files directly inside `src/cf`. Changing the viewer therefore keeps cached rates valid.
