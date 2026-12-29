"""Replay thermal and driven crystal trajectories with J=0 and J=2 reaction fluxes."""

import argparse
import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import approach, dynamics, exterior, four_body, inner, nonlinear, nuclear, study, tensor

SINGLET = Path("results/nuclear/scattering/primary.npz")
CHANNELS = ("j0_p", "j0_n", *tensor.BRANCHES)
WORK_FIELDS = (
    "duration_fs",
    "positive_work_ev",
    "net_work_ev",
    "heat_ev",
    "residual_ev",
    "balance_error_ev",
)


@dataclass
class Match:
    amplitude: np.ndarray
    release_ev: np.ndarray
    local_ev: np.ndarray
    derivative: np.ndarray
    loss: np.ndarray
    transfer: tuple


def _match(bd, surface, s, transfers, *, quintet):
    radius = bd.radius
    if radius not in transfers:
        transfers[radius] = exterior.transport(s, surface, radius)
    local = s.energies_ev - float(surface.finite(radius * 1e-5))
    if not np.all((0 < local) & (local <= 100)):
        raise ValueError("local energy outside the 0–100 eV reaction grid")
    a, L, beta = nuclear.amplitudes(transfers[radius], bd, local)
    # nuclear.amplitudes includes 1/9. Five unpolarized substates feed J=2.
    if quintet:
        a *= math.sqrt(5)
    q = np.asarray(bd.release) * 1e6
    n = 4 if quintet else 2
    if (
        beta.shape != (len(local), n)
        or a.shape != (n, len(local))
        or q.shape != (2,)
        or not np.isfinite(q).all()
        or np.any(q <= 0)
        or np.any(beta <= 0)
        or not np.allclose(-L.imag, beta.sum(axis=1), rtol=1e-8, atol=0)
    ):
        raise ArithmeticError("invalid release, channel order or total reaction flux")
    return Match(a, np.tile(q, n // 2), local, L, beta, transfers[radius])


def _level_rows(base, s, j0, j2, bound):
    for i, e in enumerate(s.energies_ev):
        row = dict(**base, level=i, e_ev=e, log10_bound_s=bound[i])
        for tag, m, channels in (("j0", j0, CHANNELS[:2]), ("j2", j2, CHANNELS[2:])):
            row[f"local_{tag}_ev"] = m.local_ev[i]
            row[f"L_{tag}_real_fm_inv"] = m.derivative[i].real
            for key, v in zip(("u_match", "P", "Q_fm"), m.transfer, strict=True):
                row[f"ln_{tag}_{key}"] = v[i]
            for c, name in enumerate(channels):
                row[f"loss_{name}_fm_inv"] = m.loss[i, c]
                row[f"log10_{name}_s"] = 2 * math.log10(abs(m.amplitude[c, i]))
                row[f"phase_{name}_rad"] = np.angle(m.amplitude[c, i])
        yield row


def _totals(values, *, rates=False):
    suffix = "_s" if rates else ""
    out = {("log10_rate_s" if rates else "log10_events"): math.log10(values.sum())}
    for name, v in zip(CHANNELS, values, strict=True):
        out[f"log10_{name}{suffix}"] = math.log10(v)
    out[f"log10_p{suffix}"] = math.log10(values[::2].sum())
    out[f"log10_n{suffix}"] = math.log10(values[1::2].sum())
    return out


def _gains(events, release_ev, work):
    output = events * release_ev
    return dict(
        log10_gain=math.log10(output.sum() / work),
        log10_j0_gain=math.log10(output[:2].sum() / work),
        log10_j2_gain=math.log10(output[2:].sum() / work),
    )


def run_case(record, variant, singlet, boundaries, mesh=nonlinear.Mesh(), *, trajectory=None):
    """Share one evolution across models, with either common or per-case singlets."""
    plan = study.Plan()
    surface = inner.Surface(record, variant)
    transfers = {}
    if trajectory is None:
        s, norm_error, match_min = nonlinear.spectrum(surface, mesh)
    else:
        s = trajectory
        norm_error, match_min = s.norm_error, s.match_min
        transfers[s.radius] = s.transfer
    steps = mesh.steps_for_gap(s.energies_ev[1] - s.energies_ev[0])
    base = dict(
        **inner._identity(record), variant=variant, levels=mesh.levels, dx_a=mesh.dx_a, steps=steps
    )
    if isinstance(singlet, dict):
        if singlet.keys() != boundaries.keys():
            raise ValueError("singlet and quintet cases must match")
        singlets = {
            name: _match(bd, surface, s, transfers, quintet=False) for name, bd in singlet.items()
        }
    else:
        shared = _match(singlet, surface, s, transfers, quintet=False)
        singlets = dict.fromkeys(boundaries, shared)
    models = {
        name: _match(bd, surface, s, transfers, quintet=True) for name, bd in boundaries.items()
    }
    j0, j2 = singlets["primary"], models["primary"]
    # Orthogonal spin/product channels are distinct ROWS of the readout matrix.
    a = np.vstack((j0.amplitude, j2.amplitude))
    q = np.concatenate((j0.release_ev, j2.release_ev))
    bound = np.maximum(exterior.log10_bound(j0.transfer), exterior.log10_bound(j2.transfer))
    bound_log = study.logsum10(bound) + math.log10(max(nuclear.MAX_RELEASE_EV, q.max()))
    levels = list(_level_rows(base, s, j0, j2, bound))
    thermal, driven, checks = [], [], []
    for temp in plan.temperatures_k:
        rates = abs(a) ** 2 @ dynamics.gibbs(s.energies_ev, temp)
        thermal.append(
            dict(
                **base,
                temperature_k=temp,
                **_totals(rates, rates=True),
                log10_output_ev_s=math.log10(rates @ q),
            )
        )
    passive = abs(a) ** 2 @ dynamics.gibbs(s.energies_ev, plan.drive_temperature_k)
    for phase in plan.phases_deg:
        if trajectory is None:
            density = np.empty((mesh.levels, mesh.levels), complex)
            drive = nuclear._drive(plan, steps, phase)
            info = dynamics.propagate(s, drive, integrated_density=density).summary()
        else:
            density, info = trajectory.observe(phase)
        duration = info["duration_fs"] * 1e-15
        work = info["positive_work_ev"]
        if abs(np.trace(density) / duration - 1) > 1e-9 or not (work >= info["net_work_ev"] > 0):
            raise ArithmeticError("invalid integrated density or work")
        events = nuclear.events(a, density)
        diag = abs(a) ** 2 @ density.diagonal().real
        incremental = (events - duration * passive) @ q / work
        limit = bound_log + math.log10(duration / work)
        gains = _gains(events, q, work)
        if gains["log10_gain"] > limit:
            raise ArithmeticError("computed gain exceeds the conditional bound")
        driven.append(
            dict(
                **base,
                temperature_k=plan.drive_temperature_k,
                phase_deg=phase,
                **{k: info[k] for k in WORK_FIELDS},
                **_totals(events),
                **gains,
                log10_output_ev=math.log10(events @ q),
                log10_recovery=math.log10(events @ q / info["net_work_ev"]),
                log10_diagonal_gain=math.log10(diag @ q / work),
                log10_baseline_events=math.log10(passive.sum() * duration),
                increment_sign=int(np.sign(incremental)),
                log10_abs_incremental_gain=math.log10(abs(incremental)) if incremental else None,
                log10_bound=limit,
                match_min=match_min,
                orthogonality_error=norm_error,
            )
        )
        if variant == "direct" and mesh == nonlinear.Mesh():
            for name, m in models.items():
                m0 = singlets[name]
                counts0 = events[:2] if m0 is j0 else nuclear.events(m0.amplitude, density)
                alt = np.concatenate((counts0, nuclear.events(m.amplitude, density)))
                release = np.concatenate((m0.release_ev, m.release_ev))
                checks.append(
                    dict(
                        **base,
                        phase_deg=phase,
                        case=name,
                        **_gains(alt, release, work),
                        log10_events=math.log10(alt.sum()),
                    )
                )
    return thermal, driven, levels, checks


def _job(args):
    record, variant, singlet, files, mesh = args
    with threadpool_limits(limits=1):
        if singlet is None:
            from .coupled import load

            singlets, models = {}, {}
            for path in files:
                singlets[path.stem], models[path.stem] = load(path)
        else:
            singlets = four_body.load(singlet)
            models = {path.stem: tensor.load(path) for path in files}
        return run_case(record, variant, singlets, models, mesh)


def _summary(rows):
    return dict(
        count=len(rows),
        parity_count=sum(r["log10_gain"] >= 0 for r in rows),
        best=max(rows, key=lambda r: r["log10_gain"]),
        max_log10_j2_gain=max(r["log10_j2_gain"] for r in rows),
        # Hypothetical spin preparation at zero extra cost, external state fixed.
        max_log10_pure_quintet=max(r["log10_j2_gain"] for r in rows) + math.log10(9 / 5),
        max_log10_pure_singlet=max(r["log10_j0_gain"] for r in rows) + math.log10(9),
        max_log10_bound=max(r["log10_bound"] for r in rows),
        max_log10_recovery=max(r["log10_recovery"] for r in rows),
        max_log10_diagonal=max(r["log10_diagonal_gain"] for r in rows),
        max_log10_incremental=max(
            (r["log10_abs_incremental_gain"] for r in rows if r["increment_sign"] == 1),
            default=None,
        ),
        max_balance_error_ev=max(r["balance_error_ev"] for r in rows),
    )


def _refine(records, direct, singlet, primary, jobs, *, _runner=_job):
    selected = {
        nonlinear._key(r) for r in direct if r["mesh"] == 4 or r["steps"] > nonlinear.Mesh.steps
    }
    for rows in (direct, inner._preferred(direct)):
        for target in ("log10_gain", "log10_bound"):
            selected.add(nonlinear._key(max(rows, key=lambda r: r[target])))
    tasks = [
        (rec, "direct", singlet, [primary], inner.FINE)
        for rec in records
        if nonlinear._label(rec) in selected
    ]
    return [row for group in inner._map(_runner, tasks, jobs) for row in group[1]]


def _key(r):
    return nonlinear._key(r), r["phase_deg"]


def rerun(
    source,
    outer,
    scattering,
    out,
    jobs=1,
    *,
    singlet=SINGLET,
    refine=False,
    verify=False,
    _runner=_job,
):
    """A separate singlet file fixes J=0. With singlet=None, read paired responses."""
    out, scattering = Path(out), Path(scattering)
    inputs = [source, outer, scattering]
    if singlet is not None:
        inputs.append(Path(singlet).parent)
    if jobs < 1:
        raise ValueError("positive number of workers required")
    if out.resolve() in {Path(p).resolve() for p in inputs}:
        raise ValueError("the output would overwrite an input archive")
    primary = scattering / "primary.npz"
    files = sorted(scattering.glob("*.npz"))
    inventory = scattering / "convergence.csv"
    if inventory.is_file():
        with inventory.open(newline="", encoding="utf-8") as f:
            expected = sorted(r["case"] for r in csv.DictReader(f))
        if sorted(p.stem for p in files) != expected:
            raise ValueError("tensor archives do not match convergence.csv")
    if singlet is None:
        from .coupled import load

        j0, j2 = load(primary)
    else:
        j0, j2 = four_body.load(singlet), tensor.load(primary)
    records = [inner.load_path(source, outer, t, verify=verify) for t in approach.datasets()]
    tasks = [
        (rec, v, singlet, files if v == "direct" else [primary], nonlinear.Mesh())
        for rec in records
        for v in inner.VARIANTS
    ]
    results = inner._map(_runner, tasks, jobs)
    thermal, driven, levels, variations = (
        [row for group in results for row in group[i]] for i in range(4)
    )
    plan = study.Plan()
    inner._check_rows(records, driven, "phase_deg", plan.phases_deg)
    inner._check_rows(records, thermal, "temperature_k", plan.temperatures_k)
    inner._check_rows(records, levels, "level", range(nonlinear.Mesh.levels))
    direct = [r for r in driven if r["variant"] == "direct"]
    preferred = inner._preferred(direct)
    leaders = [
        max((d for d in preferred if d["material"] == name), key=lambda r: r["log10_gain"])
        for name in sorted({d["material"] for d in preferred})
    ]
    leaders.sort(key=lambda r: -r["log10_gain"])
    by_case = {_key(r): r["log10_gain"] for r in direct}
    names = [p.stem for p in files]
    expected = {(k, b) for k in by_case for b in names}
    if len(variations) != len(expected) or {(_key(r), r["case"]) for r in variations} != expected:
        raise ValueError("missing or duplicated tensor variation")
    summary = dict(
        paths=len(records),
        thermal_rows=len(thermal),
        levels=len(levels),
        j0_radius_fm=j0.radius,
        j2_radius_fm=j2.radius,
        j0_release_mev=j0.release.tolist(),
        j2_release_mev=j2.release.tolist(),
        local_range_ev=[
            f(x[f"local_{tag}_ev"] for x in levels for tag in ("j0", "j2")) for f in (min, max)
        ],
        all_rows=_summary(driven),
        direct=_summary(direct),
        preferred=_summary(preferred),
        max_log10_nuclear_variation=max(r["log10_gain"] for r in variations),
        max_abs_log10_change={
            name: max(
                abs(r["log10_gain"] - by_case[_key(r)]) for r in variations if r["case"] == name
            )
            for name in names
        },
    )
    out.mkdir(parents=True, exist_ok=True)
    if refine:
        fine = _refine(records, direct, singlet, primary, jobs, _runner=_runner)
        summary["refined"] = _summary(fine)
        summary["max_abs_log10_refinement"] = max(
            abs(r["log10_gain"] - by_case[_key(r)]) for r in fine
        )
        study.save_csv(out / "refinement.csv", fine)
    for label, rows in (
        ("leaders", leaders),
        ("thermal", thermal),
        ("driven", driven),
        ("levels", levels),
        ("variations", variations),
    ):
        study.save_csv(out / f"{label}.csv", rows)
    study.save_json(out / "summary.json", summary)
    return summary


def add_arguments(parser, *, paired=False):
    model = "coupled" if paired else "tensor"
    parser.add_argument("--source", type=Path, default=Path("results/inner"))
    parser.add_argument("--outer", type=Path, default=Path("results/nonlinear"))
    parser.add_argument("--scattering", type=Path, default=Path("results") / model / "scattering")
    if not paired:
        parser.add_argument("--singlet", type=Path, default=SINGLET)
    parser.add_argument("--out", type=Path, default=Path("run") / model)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--refine", action="store_true", help="repeat selected direct cases")
    parser.add_argument("--verify", action="store_true", help="reconstruct outer energies from XML")


def execute(args):
    return rerun(
        args.source,
        args.outer,
        args.scattering,
        args.out,
        args.jobs,
        singlet=args.singlet,
        refine=args.refine,
        verify=args.verify,
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    print(json.dumps(execute(parser.parse_args(argv)), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
