"""Resolve weak matrix elements into mass, kinetic and interaction contributions."""

import argparse
import math
from pathlib import Path

import numpy as np

from . import cluster_ladder, coupled_nn, interior_integrals, solid, spinors, study


def decompose(rows, j, fit, split, nq):
    """Sum all 24 permutations for each upper-triangle entry, before surface terms."""
    keys, labels, _, _, _, scale = spinors._prepare(rows, j, fit, 1, False, 0)
    weights = solid.weights(j, keys, reduce=False)
    (n, _), (h, _) = interior_integrals.elements(rows, j, fit, split, nq=nq)
    fields = ("kinetic_mev", "central_mev", "coulomb_mev", "three_body_mev", "tensor_mev")
    for i, left in enumerate(rows):
        for k in range(i, len(rows)):
            parts = []
            for p, w in enumerate(weights[labels[i], labels[k]]):
                raw = interior_integrals.probe(left, rows[k], j, fit, split, permutation=p, nq=nq)
                v = raw[:270] * w
                parts.append(
                    [
                        raw[270:] @ w[:6],
                        v[:6].sum(),
                        v[6:78].sum(),
                        v[78:114].sum(),
                        v[114:138].sum(),
                        v[138:].sum(),
                    ]
                )
            total = np.array([math.fsum(x) for x in zip(*parts, strict=True)]) * scale[i] * scale[k]
            energy = math.fsum(total[1:])
            if not np.allclose((total[0], energy), (n[i, k], h[i, k]), rtol=1e-10, atol=3e-12):
                raise ArithmeticError("grouped and ungrouped four-body forms disagree")
            yield dict(
                bra=str(left[1]),
                ket=str(rows[k][1]),
                norm=total[0],
                **dict(zip(fields, total[1:], strict=True)),
                hamiltonian_mev=energy,
            )


def examples():
    """Include the 12 prior scalar reference integrals and mixed S/D primitives."""
    states = cluster_ladder.shapes(9)
    fit = coupled_nn.calibrate()
    for length in (12.0, 36.0):
        for j in (0, 2):
            rows = list(spinors.channel_rows(j, states, [1 / length**2]))
            group = []
            for key in (("dd", 0, 0), ("three", 1, 0, 0), ("dd", 0, 2), ("dd", 2, 2)):
                group.append(
                    min((r for r in rows if r[1] == key), key=lambda r: np.linalg.det(r[0]))
                )
            for s in (26, 32):
                for record in decompose(group, j, fit, s, 40):
                    yield dict(J=j, length_fm=length, split_fm=s, nodes=40, **record)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args(argv)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    study.save_csv(args.out, list(examples()))


if __name__ == "__main__":
    main()
