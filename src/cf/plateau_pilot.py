"""Compare J=0 threshold S factors on three outer radial grids before the larger scan.

All three grids cover 36 through 44 fm in 2 fm steps. The two extended
grids also test 46 fm. This is a small-basis diagnostic of radial sensitivity.
"""

import argparse
from dataclasses import asdict, dataclass, replace
from pathlib import Path

from threadpoolctl import threadpool_limits

from . import four_body as fb
from . import interior_basis, interior_integrals, interior_study, paired_basis, plateau_study, study

RADII = (36, 38, 40, 42, 44, 46)


@dataclass(frozen=True)
class Pilot:
    grid: str
    radius: int
    opened: int
    nd: int = 6
    nt: int = 3
    nodes: int = 32
    closed: int = 6
    compact: int = 128

    @property
    def open_ids(self):
        # The 19-width grid drops 16.6 fm, retaining the longest Gaussian.
        if self.opened == 19:
            return [i for i in range(20) if i != 16]
        return list(range(self.opened))


def primitive(b, case):
    return interior_integrals.elements(b.rows, b.j, b.fit, case.radius, jobs=1, nq=case.nodes)


def solve(b, matrices, case):
    """Share the primitive and excited-state matrices for both extended grids."""
    closed = sorted(interior_study.CLOSED[: case.closed])
    system = interior_basis.contract(b, *matrices, case.radius, jobs=1, closed_ids=closed)
    trials = (case,) if case.grid == "legacy" else (replace(case, opened=19), case)
    for trial in trials:
        pair, diag = interior_study.evaluate(system, trial, 1, orthogonal_open=True)
        if pair is None:
            raise ArithmeticError(f"rejected {trial}: {diag}")
        p, n = fb.threshold(pair[1])[1]
        yield dict(
            J=b.j,
            **asdict(trial),
            open_indices=" ".join(map(str, trial.open_ids)),
            closed_indices=" ".join(map(str, closed)),
            dimension=diag["dimension"],
            j0_p_kev_b=p,
            j0_n_kev_b=n,
            open_condition_inf=diag["open_condition_inf"],
            open_identity_error=diag["open_identity_error"],
            transported_flux_change=diag["transported_flux_change"],
        )


def build(out, *, integrate=primitive):
    rows = []
    with threadpool_limits(limits=1):
        for grid, widths, radii in (
            ("legacy", paired_basis.widths(), RADII[:-1]),
            ("extended", plateau_study.widths(), RADII),
        ):
            base = Pilot(grid, radii[0], len(widths))
            b = interior_basis.make(0, widths, nd=base.nd, nt=base.nt, compact=base.compact, jobs=1)
            for radius in radii:
                print("pilot", grid, radius, flush=True)
                case = replace(base, radius=radius)
                rows.extend(solve(b, integrate(b, case), case))
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    study.save_csv(out / "pilot.csv", rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    build(parser.parse_args(argv).out)


if __name__ == "__main__":
    main()
