"""Build paired all-orders four-nucleon surface archives for crystal replay."""

import argparse
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import coupled, coupled_basis, coupled_nn, study, tensor_benchmark
from . import four_body as fb

BASE = (9, 5, 19, 420, 13, 12.0)
MODELS = {
    "primary": BASE,
    "small": (7, 4, 14, 120, 13, 11.0),
    "other": (8, 5, 17, 265, 37, 11.0),
    "large": (10, 6, 21, 600, 13, 12.0),
    "triplet": (8, 4, 16, 190, 13, 12.0),
    "refit": BASE,
}
RANGES = (2.0, 2.6)
LABELS = ("j0_p", "j0_n", "d1_p", "d1_n", "d3_p", "d3_n")


@dataclass(frozen=True)
class Case:
    name: str
    model: str = "primary"
    cutoff: float = 1.29624
    four_index: int | None = 0
    radius: float = 40.0
    num: int = 72
    width: float = 7.0
    tol: float = 1.0e-11
    matching: str = "symmetric"
    dd_scale: float = 1.0

    def options(self):
        return dict(
            radius=self.radius, num=self.num, width=self.width, tol=self.tol, matching=self.matching
        )


CASES = (
    Case("primary"),
    Case("no_four", four_index=None),
    Case("range26", four_index=1),
    Case("projectors", matching="channel"),
    Case("r32", radius=32.0),
    Case("r48", radius=48.0),
    Case("norm", tol=1.0e-10),
    Case("degree", num=90),
    Case("sd_only", dd_scale=0.0),
    Case("soft", cutoff=1.0),
    Case("hard", cutoff=1.6),
    Case("small", "small"),
    Case("other", "other"),
    Case("triplet", "triplet"),
    Case("refit", "refit"),
    Case("large", "large"),
)


def build(name, jobs):
    settings = MODELS[name]
    fits = [
        coupled_nn.calibrate(cutoff, fit_scattering=name in ("refit", "triplet"))
        for cutoff in dict.fromkeys(c.cutoff for c in CASES if c.model == name)
    ]
    raw = coupled_basis.primitives(settings, [x.cutoff for x in fits], jobs, fits[0].central_cutoff)
    hyper = coupled_basis.four_force(settings, RANGES, jobs)
    return {
        fit.cutoff: coupled.contract(settings, raw, fit, k, hyper) for k, fit in enumerate(fits)
    }


def report(case, model, ss, pair, strength):
    c = model.clusters
    nd, nt, nr, nc, seed, largest = MODELS[case.model]
    alpha = -pair[0].poles[0] - c.thresholds[0]
    if strength is not None and abs(alpha - 28.30) > 1.0e-6:
        raise ArithmeticError("alpha pole missed its calibration")
    row = dict(
        case=case.name,
        basis=case.model,
        nd=nd,
        nt=nt,
        nr=nr,
        compact=nc,
        seed=seed,
        largest_fm=largest,
        radius_fm=case.radius,
        degree=case.num,
        width_fm=case.width,
        norm_cut=case.tol,
        matching=case.matching,
        dd_scale=case.dd_scale,
        **asdict(c.fit),
        three_body_mev=c.force,
        four_radius_fm=RANGES[case.four_index] if strength is not None else None,
        four_body_mev=strength,
        triton_mev=-c.thresholds[1],
        helion_mev=-c.thresholds[2],
        alpha_mev=alpha,
        triton_pd=c.probabilities[1],
        helion_pd=c.probabilities[2],
        dd_projected_mev=c.projected[0],
        triton_projected_mev=c.projected[1],
        helion_projected_mev=c.projected[2],
        qp_mev=pair[0].release[0],
        qn_mev=pair[0].release[1],
        min_norm=min(b.min_norm for b in ss.values()),
    )
    diag = []
    grid = np.linspace(0.0, 1.0e-4, 41)
    for surface in pair:
        j = surface.J
        a, partial = fb.threshold(surface)
        diag.extend((2 * j + 1) * partial)
        L, beta, _ = surface.react(grid)
        if np.any(beta <= 0) or np.any(L.real <= 0):
            raise ArithmeticError(f"unexpected coupled flux for {case.name} J={j}")
        row.update(
            {
                f"j{j}_rank": len(surface.poles),
                f"j{j}_real_a_fm": a.real,
                f"j{j}_imag_a_fm": a.imag,
                f"j{j}_min_abs_pole_mev": np.min(abs(surface.poles)),
                f"j{j}_real_L_fm_inv": L[0].real,
                f"j{j}_loss_fm_inv": -L[0].imag,
                f"j{j}_flux_error": np.max(abs(L.imag + beta.sum(axis=-1))),
            }
        )
    row.update({k + "_kev_b": v for k, v in zip(LABELS, diag, strict=True)})
    row.update(sp_kev_b=sum(diag[::2]), sn_kev_b=sum(diag[1::2]))
    return row


def beam(pair):
    rows = []
    for energy in (1.0e-6, 1.0e-4, 1.0e-3):
        branches = []
        for s in pair:
            L, beta, _ = s.react(energy)
            branches.extend(tensor_benchmark.factors(s.radius, energy, L, beta, s.J))
        rows.append(
            dict(
                energy_kev=1000 * energy,
                **{k + "_kev_b": v for k, v in zip(LABELS, branches, strict=True)},
                sp_kev_b=sum(branches[::2]),
                sn_kev_b=sum(branches[1::2]),
            )
        )
    return rows


def evaluate(out, case, model, ss):
    pair, strength = coupled.diagonalize(
        model, ss, radius=case.radius, dd_scale=case.dd_scale, four_index=case.four_index
    )
    row = report(case, model, ss, pair, strength)
    coupled.save(out / (case.name + ".npz"), pair)
    if case.name == "primary":
        study.save_csv(out / "beam.csv", beam(pair))
    print(case.name, row["sp_kev_b"], row["sn_kev_b"], flush=True)
    return row


def generate(out, jobs=4):
    if jobs < 1:
        raise ValueError("at least one worker required")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    with threadpool_limits(limits=1):
        for name in MODELS:
            cases = [c for c in CASES if c.model == name]
            models = build(name, jobs)
            prev = None
            for case in cases:
                model = models[case.cutoff]
                key = (case.cutoff, case.options())
                if key != prev:
                    ss = coupled.blocks(model, **case.options())
                    prev = key
                rows.append(evaluate(out, case, model, ss))
            del models
    study.save_csv(out / "convergence.csv", rows)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("run/coupled/scattering"))
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args(argv)
    generate(args.out, args.jobs)


if __name__ == "__main__":
    main()
