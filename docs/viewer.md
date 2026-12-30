# The 3D viewer

[viewer.html](viewer.html) plays the calculated motion of a deuteron pair inside each crystal. It is one file with no libraries or network requests. Download it and open it in a browser that supports WebGL 2.

Drag to rotate. Scroll or pinch to zoom. With the picture focused, the arrow keys rotate, plus and minus zoom and the space bar plays or pauses. If your system asks for reduced motion, the page opens paused.

## What is calculated

**Driven pair.** Each of the 39 crystal paths uses its latest electronic surface, with a 6³ momentum mesh and the finest inner quadrature. For each of the four pulse phases, the exporter repeats the split-step evolution in [`cf.dynamics`](../src/cf/dynamics.py) and records the probability of every separation at 201 times. The spacing, pulse force and shift of the cloud all come from this history. The rate, work and energy return come from the [driven table](../results/refined/driven.csv) for the largest nuclear basis.

**Group pattern.** This shows the displacement pattern with the largest nearest-pair stretch from the [wave search](waves.md). It is a geometric result. It has no frequency, amplitude, energy or fusion rate.

## What is only drawn

- The model follows a single separation. The page places it along the line between the two sites and splits it equally between the deuterons.
- The clouds have a fixed thickness across that line so that they are visible. It carries no information.
- Shifts away from the starting distribution are drawn five times larger by default, because the calculated average moves by only about 0.05 Å. Choose **True size** to remove this. The printed distances are never enlarged.
- Atom sizes, colors and sticks are visual aids. In the close view, atoms that would block the pair shrink away.
- The speed and size of the group pattern are arbitrary.

## Rebuild the page

```sh
python -m cf.viewer --out docs/viewer.html --jobs 4
```

The build stops if a pulse duration or work value differs from the archive by more than one part in a million, or if the replayed state differs from `cf.dynamics.propagate`. Each cloud is stored as 17 quantiles of the separation, from a probability of 0.0001 to 0.9999. The page interpolates between them and between recorded times. Rounding changes a shift by less than 0.0004 Å.

The code is in its own subpackage because `cf.refined_replay` fingerprints the source files directly inside `src/cf`. Changing the viewer therefore keeps cached rates valid.
