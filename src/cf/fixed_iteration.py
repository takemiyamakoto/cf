"""Isolate iteration by keeping the previous tensor channels and force parameters fixed."""

import argparse
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, eigh
from threadpoolctl import threadpool_limits

from . import coupled, coupled_study, study, tensor, tensor_basis, tensor_nn
from . import four_body as fb


def iterate(problem, singlet, scale=1.0):
    """All returns between the original ⁵S₂ and ¹D₂/³D₂ states, no other tensor blocks."""
    if singlet.radius != problem.radius or not np.allclose(
        singlet.release, problem.release, atol=1.0e-9, rtol=0
    ):
        raise ValueError("singlet and quintet thresholds or matching radii differ")
    s = problem.sectors[2]
    ns = len(s.poles)
    strength = tensor_nn.calibrate(float(problem.space.cutoffs[0])).strength * scale
    h = np.diag(np.concatenate([problem.sectors[i].poles for i in (2, 0, 1)]))
    edge = block_diag(*(problem.sectors[i].edge for i in (2, 0, 1)))
    start = ns
    for i in (0, 1):
        d = problem.sectors[i]
        part = slice(start, start + len(d.poles))
        v = strength * ((d.transform.T @ problem.space.couplings[i][0]) @ s.transform)
        h[part, :ns] = v
        h[:ns, part] = v.T
        start += len(d.poles)
    poles, v = eigh(h, overwrite_a=True, driver="evd")
    return (
        coupled.Surface(0, singlet.radius, singlet.release, singlet.poles, singlet.residues, True),
        coupled.Surface(2, problem.radius, singlet.release, poles, edge @ v, True),
    )


def generate(space, singlet, out):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    pair = iterate(tensor.Problem.build(space), singlet)
    coupled.save(out / "primary.npz", pair)
    study.save_csv(out / "beam.csv", coupled_study.beam(pair))
    print(coupled_study.beam(pair)[0])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument(
        "--singlet", type=Path, default=Path("results/nuclear/scattering/primary.npz")
    )
    parser.add_argument("--out", type=Path, default=Path("run/coupled/fixed/scattering"))
    args = parser.parse_args(argv)
    with threadpool_limits(limits=1):
        model = tensor_basis.space(*fb.MODELS["primary"], cutoffs=(1.29624,), jobs=args.jobs)
        generate(model, fb.load(args.singlet), args.out)


if __name__ == "__main__":
    main()
