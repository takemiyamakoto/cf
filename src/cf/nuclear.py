"""Run the crystal dynamics with a finite-radius D–D reaction calculation."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.constants import physical_constants
from scipy.special import logsumexp
from threadpoolctl import threadpool_limits

from . import approach, chiral, dynamics, exterior, four_body, inner, nonlinear, pair, study

LN10 = math.log(10)
SPIN = 1 / 9
MAX_RELEASE_EV = 4.1e6
# The central Hamiltonian uses an isospin-averaged nucleon mass. Match κ u'
# to the physical deuteron reduced mass outside. 1 eV Å² = 10⁴ MeV fm².
MATCH = four_body.KAPPA[0] / (pair._KINETIC * 1.0e4)


def physical_releases():
    """Energy from rest masses, for the published comparison only."""

    def mass(name):
        return physical_constants[name + " mass energy equivalent in MeV"][0]

    return 2 * mass("deuteron") - np.array(
        [mass("triton") + mass("proton"), mass("helion") + mass("neutron")]
    )


def amplitudes(transfer, boundary, energies_ev):
    """Complex outgoing amplitudes in s^(-1/2), per randomly oriented site pair."""
    L, beta, amp = boundary.react(energies_ev * 1e-6)
    L *= MATCH
    beta *= MATCH
    if not np.all(L.real >= 0) or not np.all(np.isfinite(amp)):
        raise ArithmeticError("cannot apply the nonresonant comparison")
    _, lp, lq = transfer
    rates = np.array([exterior.log10_flux(transfer, L, b) for b in beta.T])
    # Match at the same nuclear radius for every vibrational state. Different
    # channels are distinguishable and never added at the amplitude level.
    phase = np.angle(amp.T) - np.angle(L + np.exp(lp - lq))
    scaled = np.sqrt(SPIN) * 10 ** (0.5 * rates) * np.exp(1j * phase)
    return scaled, L, beta


def events(amplitude, density):
    """One component per product channel, given the time-integrated density matrix."""
    value = np.einsum("ci,ij,cj->c", amplitude, density, amplitude.conj())
    if (
        not np.isfinite(value).all()
        or np.any(value.real <= 0)
        or np.any(abs(value.imag) > value.real * 1e-8)
    ):
        raise ArithmeticError("nonpositive or unresolved integrated flux")
    return value.real


def _chiral_amplitudes(s, case="central"):
    return np.sqrt(np.array(chiral.coefficients(case))[:, None]) * 10 ** (0.5 * s.log10_contact_a3)


def _drive(plan, steps, phase):
    return dynamics.Drive(
        temperature_k=plan.drive_temperature_k,
        phase_deg=phase,
        coupling=plan.couplings[0],
        steps_per_cycle=steps,
        relaxation_fs=plan.relaxation_fs,
        dephasing_fs=plan.dephasing_fs,
    )


def _row(events, release):
    return dict(
        log10_events=math.log10(events.sum()),
        log10_p=math.log10(events[0]),
        log10_n=math.log10(events[1]),
        log10_output_ev=math.log10(events @ release * 1e6),
    )


def run_case(record, variant, boundaries, mesh=nonlinear.Mesh()):
    """A single set of quantum trajectories serves all independent nuclear readouts."""
    plan = study.Plan()
    surface = inner.Surface(record, variant)
    s, norm_error, match_min = nonlinear.spectrum(surface, mesh)
    steps = mesh.steps_for_gap(s.energies_ev[1] - s.energies_ev[0])
    base = dict(
        **inner._identity(record), variant=variant, levels=mesh.levels, dx_a=mesh.dx_a, steps=steps
    )
    transfer = {}
    amplitudes_by_model = {}
    for name, bd in boundaries.items():
        if bd.radius not in transfer:
            transfer[bd.radius] = exterior.transport(s, surface, bd.radius)
        # Finite crystal energy varies negligibly on the nuclear scale.
        local = s.energies_ev - float(surface.finite(bd.radius * 1e-5))
        if min(local) <= 0 or max(local) > 1000:
            raise ValueError("unexpected local collision energy")
        a, L, beta = amplitudes(transfer[bd.radius], bd, local)
        amplitudes_by_model[name] = a
        if name == "primary":
            boundary = bd
            tr = transfer[bd.radius]
            ceiling = exterior.log10_bound(tr)
            level_rows = [
                dict(
                    **base,
                    level=i,
                    e_ev=e,
                    local_ev=local[i],
                    L_real_fm_inv=L[i].real,
                    loss_p_fm_inv=beta[i, 0],
                    loss_n_fm_inv=beta[i, 1],
                    log10_p_s=2 * math.log10(abs(a[0, i])),
                    log10_n_s=2 * math.log10(abs(a[1, i])),
                    phase_p_rad=np.angle(a[0, i]),
                    phase_n_rad=np.angle(a[1, i]),
                    log10_bound_s=ceiling[i],
                    ln_u_match=tr[0][i],
                    ln_P=tr[1][i],
                    ln_Q_fm=tr[2][i],
                )
                for i, e in enumerate(s.energies_ev)
            ]
    primary = amplitudes_by_model["primary"]
    ceiling_log = logsumexp(ceiling * LN10) / LN10
    literature = _chiral_amplitudes(s)
    q = boundary.release
    thermal = []
    for temp in plan.temperatures_k:
        pop = dynamics.gibbs(s.energies_ev, temp)
        rates = abs(primary) ** 2 @ pop
        thermal.append(
            dict(
                **base,
                temperature_k=temp,
                log10_rate_s=math.log10(rates.sum()),
                log10_p_s=math.log10(rates[0]),
                log10_n_s=math.log10(rates[1]),
                log10_output_ev_s=math.log10(rates @ q * 1e6),
                log10_chiral_rate_s=math.log10((literature**2 @ pop).sum()),
                log10_old_rate_s=pair.thermal_log10_rate(s, temp),
            )
        )
    pop = dynamics.gibbs(s.energies_ev, plan.drive_temperature_k)
    passive = abs(primary) ** 2 @ pop
    driven = []
    checks = []
    for phase in plan.phases_deg:
        density = np.empty((mesh.levels, mesh.levels), complex)
        trace = dynamics.propagate(s, _drive(plan, steps, phase), integrated_density=density)
        legacy = trace.summary()
        duration = legacy["duration_fs"] * 1e-15
        work = legacy["positive_work_ev"]
        if abs(np.trace(density) / duration - 1) > 1e-9 or not (work >= legacy["net_work_ev"] > 0):
            raise ArithmeticError("invalid integrated density or work")
        # Verify the independent density integral against the time series.
        old = events(10 ** (0.5 * s.log10_rates[None, :]), density)[0]
        if abs(math.log10(old) - legacy["log10_events"]) > 1e-8:
            raise ArithmeticError("inconsistent time integration")
        counts = events(primary, density)
        output = counts @ q * 1e6
        diag = abs(primary) ** 2 @ density.diagonal().real
        inc = (counts - passive * duration) @ q * 1e6 / work
        reference = events(literature, density)
        upper = events(_chiral_amplitudes(s, "upper"), density)
        ceiling_gain = ceiling_log + math.log10(duration * MAX_RELEASE_EV / work)
        if math.log10(output / work) > ceiling_gain:
            raise ArithmeticError("reaction rate exceeds conditional bound")
        row = dict(
            **base,
            temperature_k=plan.drive_temperature_k,
            phase_deg=phase,
            **{
                k: legacy[k]
                for k in (
                    "duration_fs",
                    "positive_work_ev",
                    "net_work_ev",
                    "heat_ev",
                    "residual_ev",
                    "balance_error_ev",
                )
            },
            **_row(counts, q),
            log10_gain=math.log10(output / work),
            log10_recovery=math.log10(output / legacy["net_work_ev"]),
            increment_sign=int(np.sign(inc)),
            log10_abs_incremental_gain=math.log10(abs(inc)) if inc else None,
            log10_baseline_events=math.log10(passive.sum() * duration),
            log10_diagonal_gain=math.log10(diag @ q * 1e6 / work),
            log10_chiral_gain=math.log10(reference @ physical_releases() * 1e6 / work),
            log10_chiral_upper_gain=math.log10(upper @ physical_releases() * 1e6 / work),
            log10_old_gain=legacy["log10_gain"],
            log10_bound=ceiling_gain,
            match_min=match_min,
            orthogonality_error=norm_error,
        )
        driven.append(row)
        for name, a in amplitudes_by_model.items():
            other = events(a, density)
            checks.append(
                dict(
                    **base,
                    phase_deg=phase,
                    case=name,
                    log10_gain=math.log10(other @ boundaries[name].release * 1e6 / work),
                    log10_events=math.log10(other.sum()),
                )
            )
    return thermal, driven, level_rows, checks


def _job(args):
    record, source, variant, mesh = args
    with threadpool_limits(limits=1):
        names = ["primary"]
        if variant == "direct" and mesh.levels == nonlinear.Mesh.levels:
            names += sorted((set(four_body.CHECKS) | set(four_body.MODELS)) - {"primary"})
        surfaces = {name: four_body.load(Path(source) / (name + ".npz")) for name in names}
        return run_case(record, variant, surfaces, mesh)


def _summary(rows):
    def highest(name):
        return max(r[name] for r in rows)

    return dict(
        count=len(rows),
        parity_count=sum(r["log10_gain"] >= 0 for r in rows),
        best=max(rows, key=lambda r: r["log10_gain"]),
        chiral=max(rows, key=lambda r: r["log10_chiral_gain"]),
        max_log10_bound=highest("log10_bound"),
        max_log10_recovery=highest("log10_recovery"),
        max_log10_chiral_upper=highest("log10_chiral_upper_gain"),
        max_log10_diagonal=highest("log10_diagonal_gain"),
        max_log10_incremental=max(
            (r["log10_abs_incremental_gain"] for r in rows if r["increment_sign"] == 1),
            default=None,
        ),
        max_balance_error_ev=highest("balance_error_ev"),
    )


def _gather(records, out, results, refined):
    thermal, driven, levels, checks = (
        [row for group in results for row in group[i]] for i in range(4)
    )
    plan = study.Plan()
    inner._check_rows(records, driven, "phase_deg", plan.phases_deg)
    inner._check_rows(records, thermal, "temperature_k", plan.temperatures_k)
    inner._check_rows(records, levels, "level", range(nonlinear.Mesh.levels))
    direct = [row for row in driven if row["variant"] == "direct"]
    preferred = inner._preferred(direct)
    leaders = [
        max((d for d in preferred if d["material"] == name), key=lambda r: r["log10_gain"])
        for name in sorted({d["material"] for d in preferred})
    ]
    leaders.sort(key=lambda r: -r["log10_gain"])
    variations = [r for r in checks if r["variant"] == "direct"]
    basis = set(four_body.MODELS) | set(four_body.CHECKS)

    def key(row):
        return nonlinear._key(row), row["phase_deg"]

    by_case = {key(r): r["log10_gain"] for r in direct}
    if len(variations) != len(basis) * len(direct) or {(key(c), c["case"]) for c in variations} != {
        (k, b) for k in by_case for b in basis
    }:
        raise ValueError("missing or duplicated nuclear variation")
    summary = dict(
        paths=len(records),
        thermal_rows=len(thermal),
        levels=len(levels),
        local_range_ev=[f(x["local_ev"] for x in levels) for f in (min, max)],
        all_rows=_summary(driven),
        direct=_summary(direct),
        preferred=_summary(preferred),
        max_log10_nuclear_variation=max(x["log10_gain"] for x in variations),
        max_abs_log10_change={
            b: max(abs(d["log10_gain"] - by_case[key(d)]) for d in variations if d["case"] == b)
            for b in sorted(basis)
        },
    )
    out.mkdir(parents=True, exist_ok=True)
    if refined:
        fine = [row for group in refined for row in group[1]]
        summary["refined"] = _summary(fine)
        summary["max_abs_log10_refinement"] = max(
            abs(r["log10_gain"] - by_case[key(r)]) for r in fine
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


def rerun(source, outer, scattering, out, jobs=1, *, refine=False, verify=False):
    if jobs < 1:
        raise ValueError("positive number of workers required")
    if Path(out).resolve() in {Path(p).resolve() for p in (source, outer, scattering)}:
        raise ValueError("the output would overwrite an input archive")
    records = [inner.load_path(source, outer, t, verify=verify) for t in approach.datasets()]
    tasks = [(r, scattering, v, nonlinear.Mesh()) for r in records for v in inner.VARIANTS]
    results = inner._map(_job, tasks, jobs)
    refined = []
    if refine:
        rows = [r for group in results for r in group[1] if r["variant"] == "direct"]
        selected = {
            nonlinear._key(r) for r in rows if r["mesh"] == 4 or r["steps"] > nonlinear.Mesh.steps
        }
        for group in (rows, inner._preferred(rows)):
            for target in ("log10_gain", "log10_bound"):
                selected.add(nonlinear._key(max(group, key=lambda r: r[target])))
        tasks = [
            (rec, scattering, "direct", inner.FINE)
            for rec in records
            if nonlinear._label(rec) in selected
        ]
        refined = inner._map(_job, tasks, jobs)
    return _gather(records, Path(out), results, refined)


def add_arguments(parser):
    parser.add_argument("--source", type=Path, default=Path("results/inner"))
    parser.add_argument("--outer", type=Path, default=Path("results/nonlinear"))
    parser.add_argument("--scattering", type=Path, default=Path("results/nuclear/scattering"))
    parser.add_argument("--out", type=Path, default=Path("run/nuclear"))
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--refine", action="store_true", help="repeat selected paths at higher resolution"
    )
    parser.add_argument("--verify", action="store_true", help="reconstruct outer energies from XML")
    parser.add_argument("--plot", action="store_true", help="render the energy return and bounds")


def execute(args):
    summary = rerun(
        args.source,
        args.outer,
        args.scattering,
        args.out,
        args.jobs,
        refine=args.refine,
        verify=args.verify,
    )
    if args.plot:
        from .nuclear_figure import render

        render(args.out, args.out)
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    args = parser.parse_args(argv)
    print(json.dumps(execute(args), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
