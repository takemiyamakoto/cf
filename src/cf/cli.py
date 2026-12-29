"""Command line interface for the reproducible crystal screening calculations."""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict
from pathlib import Path

from threadpoolctl import threadpool_limits

from . import beam, coupled_replay, crystals, inner, molecule, nuclear, pair, tensor_replay
from .dynamics import Drive, propagate
from .study import Plan, incremental, save_csv, save_json, scan, structure_set


def _show(data):
    print(json.dumps(data, indent=2, allow_nan=False))


def _catalog():
    return [
        {
            "name": c.name,
            "deuterons": c.deuteron_count,
            "quantum_mev": c.quantum_mev,
            "density_d_m3": c.density_d_m3,
            "notes": c.notes,
            "shells": [
                {"distance_a": s.distance_a, "pairs_per_cell": s.pairs_per_cell}
                for s in crystals.shells(c)
            ],
        }
        for c in structure_set(Plan())
    ]


def _trace(args):
    if args.cif is not None:
        if args.quantum_mev is None:
            raise ValueError("--cif requires --quantum-mev")
        c = crystals.Crystal.from_cif(args.cif, name=args.cif.stem, quantum_mev=args.quantum_mev)
    else:
        c = structure_set(Plan(materials=(args.material or "PdD075",)))[0]
    c = c.strained(args.strain)
    shells = crystals.shells(c, args.cutoff_a)
    if not 1 <= args.shell <= len(shells):
        raise ValueError("shell outside radial cutoff")
    shell = shells[args.shell - 1]
    quantum = c.quantum_mev if args.quantum_mev is None else args.quantum_mev
    cfg = Drive(**{key: getattr(args, key) for key in asdict(Drive())})
    with threadpool_limits(limits=1):
        s = pair.solve(shell.distance_a, quantum, args.screening_a, args.levels, dx_a=args.dx_a)
        t = propagate(s, cfg)
        metrics = t.summary(args.efficiency, args.overhead_ev)
    baseline = pair.thermal_log10_rate(s, cfg.temperature_k) + math.log10(
        metrics["duration_fs"] * 1e-15
    )
    metrics.update(incremental(metrics, baseline))
    report = {
        "material": c.name,
        "cell_a": c.atoms.cell.array.tolist(),
        "symbols": c.atoms.get_chemical_symbols(),
        "fractional_positions": c.atoms.get_scaled_positions().tolist(),
        "shell": args.shell,
        "cutoff_a": args.cutoff_a,
        "distance_a": shell.distance_a,
        "pairs_cell": shell.pairs_per_cell,
        "strain": args.strain,
        "screening_a": args.screening_a,
        "quantum_mev": quantum,
        "levels": args.levels,
        "dx_a": args.dx_a,
        "efficiency": args.efficiency,
        "overhead_ev": args.overhead_ev,
        "drive": asdict(cfg),
        "metrics": metrics,
    }
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    save_json(out / "trace.json", report)
    save_csv(
        out / "levels.csv",
        [
            dict(
                level=n,
                energy_ev=e,
                log10_contact_a3=s.log10_contact_a3[n],
                log10_rate_s=s.log10_rates[n],
                final_population=t.rho[n, n].real,
            )
            for n, e in enumerate(s.energies_ev)
        ],
    )
    save_csv(
        out / "history.csv",
        [
            dict(
                time_fs=value,
                midpoint_force_ev_a=t.force_ev_a[i],
                mean_distance_a=t.mean_a[i],
                excess_ev=t.excess_ev[i],
                to_bath_ev=t.to_bath_ev[i],
                work_ev=t.work_ev[i],
                log10_rate_s=t.log10_rates[i],
                log10_diagonal_rate_s=t.log10_diagonal_rates[i],
                purity=t.purity[i],
                edge_fraction=t.edge_fraction[i],
            )
            for i, value in enumerate(t.times_fs)
        ],
    )
    if args.arrays:
        import numpy as np

        np.savez_compressed(
            out / "wavefunctions.npz",
            x_a=s.x_a,
            potential_ev=s.potential_ev,
            u=s.psi,
            energies_ev=s.energies_ev,
            final_rho=t.rho,
        )
    return report


def _frozen(args):
    from .frozen import point, summarize

    args.out.mkdir(parents=True, exist_ok=True)
    if args.step_a <= 0:
        raise ValueError("use a positive displacement")
    points = []
    for i in range(3 if args.richardson else 2):
        item = point(
            args.lattice_a,
            i * args.step_a,
            args.k_grid,
            args.cutoff_ha,
            args.smear_ev,
            multigrid=args.multigrid,
        )
        points.append(item)
        save_json(args.out / f"point-{i}.json", item)
    data = summarize(points)
    save_json(args.out / "phonon.json", data)
    return data


def parser():
    p = argparse.ArgumentParser(
        prog="cf", description="Deuterium pair quantum dynamics and energy audits"
    )
    cmds = p.add_subparsers(dest="command", required=True)
    cmds.add_parser("catalog", help="list structures, shell distances and multiplicities")
    cmds.add_parser("benchmark", help="report separate molecular and beam checks")
    run = cmds.add_parser("scan", help="evaluate a grid of crystal and pulse parameters")
    mode = run.add_mutually_exclusive_group()
    mode.add_argument("--quick", action="store_true", help="two structures and two phases")
    mode.add_argument("--plan", type=Path, help="JSON overrides for the default Plan")
    run.add_argument("--out", type=Path, default=Path("run/scan"))
    run.add_argument("--plot", action="store_true")
    run.add_argument("--progress", action="store_true")
    plot = cmds.add_parser("plot", help="plot completed scan")
    check = cmds.add_parser(
        "audit", help="refine a completed scan maximum and vary physical inputs"
    )
    check.add_argument(
        "--exponent", type=int, default=5, help="base-two log of sample count per host"
    )
    for cmd in (plot, check):
        cmd.add_argument("directory", type=Path, help="path to a completed scan")
    for cmd in (run, check):
        cmd.add_argument("--jobs", type=int, default=1)
    tr = cmds.add_parser(
        "trace",
        help="save a single time history and spectrum",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    src = tr.add_mutually_exclusive_group()
    src.add_argument("--material", help="catalog name, defaults to PdD075")
    src.add_argument(
        "--cif", type=Path, help="one ordered CIF, all hydrogen sites interpreted as D"
    )
    tr.add_argument("--quantum-mev", type=float, help="override optical proxy, required for CIF")
    tr.add_argument("--shell", type=int, default=1, help="one-based shell number")
    tr.add_argument("--out", type=Path, default=Path("run/trace"))
    tr.add_argument(
        "--arrays", action="store_true", help="also save wavefunctions and final density matrix"
    )
    for key, default in {
        "strain": 0.0,
        "levels": 40,
        "dx_a": 0.003,
        "cutoff_a": 4.2,
        "efficiency": 1.0,
        "overhead_ev": 0.0,
        "screening_a": 0.4,
        **asdict(Drive()),
    }.items():
        tr.add_argument(
            "--" + key.replace("_", "-"),
            type=type(default),
            default=default,
            help=key.replace("_", " "),
        )
    w = cmds.add_parser(
        "waves", help="search periodic displacement patterns for compatible bond motion"
    )
    w.add_argument("--out", type=Path, default=Path("run/waves"))
    w.add_argument("--mesh", type=int, default=6)
    dft = cmds.add_parser("electronic", help="rebuild the electronic dataset with Quantum ESPRESSO")
    dft.add_argument("--work", type=Path, default=Path("run/qe"))
    dft.add_argument("--pseudo", type=Path, default=Path("run/pseudo"))
    dft.add_argument(
        "--download", action="store_true", help="download and verify the five PSlibrary files"
    )
    dft.add_argument("--pw", default="pw.x")
    dft.add_argument("--post", default="pp.x")
    dft.add_argument("--inputs-only", action="store_true")
    rerun = cmds.add_parser(
        "screened", help="compute screening and rerun the thermal and driven models"
    )
    rerun.add_argument("--source", type=Path, default=Path("results/screened"))
    rerun.add_argument(
        "--refine", action="store_true", help="repeat two cases with finer nuclear resolution"
    )
    rerun.add_argument("--plot", action="store_true", help="render the comparison figure")
    for cmd in (dft, rerun):
        cmd.add_argument("--out", type=Path, default=Path("run/screened"))
        cmd.add_argument("--jobs", type=int, default=1)
    paths = cmds.add_parser(
        "approach", help="compute self-consistent pair paths using Quantum ESPRESSO"
    )
    paths.add_argument("--work", type=Path, default=Path("run/path-work"))
    paths.add_argument("--pseudo", type=Path, default=Path("run/pseudo"))
    paths.add_argument("--download", action="store_true", help="fetch and verify PSlibrary files")
    paths.add_argument("--pw", default="pw.x")
    paths.add_argument("--inputs-only", action="store_true")
    nonlin = cmds.add_parser(
        "nonlinear", help="rerun fusion and sensitivity checks on constrained energy surfaces"
    )
    nonlin.add_argument("--source", type=Path, default=Path("results/nonlinear"))
    nonlin.add_argument(
        "--refine", action="store_true", help="refine the selected high-priority cases"
    )
    nonlin.add_argument(
        "--plot", action="store_true", help="render density, barrier and gain comparisons"
    )
    for cmd in (paths, nonlin):
        cmd.add_argument("--out", type=Path, default=Path("run/nonlinear"))
        cmd.add_argument("--jobs", type=int, default=1)
    inner.add_arguments(
        cmds.add_parser("inner", help="rerun fusion with calculated energies below 0.20 Å")
    )
    nuclear.add_arguments(
        cmds.add_parser("nuclear", help="match four-nucleon reactions to the crystal wavefunctions")
    )
    tensor_replay.add_arguments(
        cmds.add_parser("tensor", help="combine singlet and tensor-driven D–D fusion in crystals")
    )
    coupled_replay.add_arguments(
        cmds.add_parser("coupled", help="replay coupled J=0 and J=2 D–D fusion in crystals")
    )
    fr = cmds.add_parser(
        "frozen", help="periodic PySCF TiD2 frozen-phonon check (optional dft extra)"
    )
    fr.add_argument("--lattice-a", type=float, default=4.44)
    fr.add_argument("--k-grid", type=int, default=2)
    fr.add_argument("--cutoff-ha", type=float, default=85.0)
    fr.add_argument("--step-a", type=float, default=0.04)
    fr.add_argument("--smear-ev", type=float, default=0.2)
    fr.add_argument("--richardson", action="store_true")
    fr.add_argument("--multigrid", action="store_true")
    fr.add_argument("--out", type=Path, default=Path("run/phonon"))
    return p


def main(argv=None):
    p = parser()
    args = p.parse_args(argv)
    try:
        if args.command == "scan":
            plan = Plan.quick() if args.quick else Plan()
            if args.plan:
                settings = json.loads(args.plan.read_text(encoding="utf-8"))
                try:
                    plan = Plan(**settings)
                except TypeError as exc:
                    raise ValueError("invalid plan. " + str(exc)) from exc
            report = scan(plan, args.out, args.jobs, args.progress)
            if args.plot:
                from .figures import overview

                overview(args.out)
            _show(report)
        elif args.command == "catalog":
            _show(_catalog())
        elif args.command == "benchmark":
            _show({"beam": beam.benchmark(), "molecule": molecule.benchmark()})
        elif args.command == "trace":
            _show(_trace(args))
        elif args.command == "audit":
            from .audit import audit

            _show(audit(args.directory, args.jobs, args.exponent))
        elif args.command == "plot":
            from .figures import overview

            print(overview(args.directory))
        elif args.command == "waves":
            from .waves import survey

            _show(survey(args.out, args.mesh))
        elif args.command == "electronic":
            from .qe import generate

            _show(
                generate(
                    args.work,
                    args.out,
                    args.pseudo,
                    pw=args.pw,
                    post=args.post,
                    jobs=args.jobs,
                    download=args.download,
                    inputs_only=args.inputs_only,
                )
            )
        elif args.command == "screened":
            from .screening import rerun

            _show(rerun(args.source, args.out, args.jobs))
            if args.refine:
                from .screening import refine

                refine(args.source, args.out)
            if args.plot:
                from .screen_figure import render

                render(args.out)
        elif args.command == "approach":
            from .approach import generate

            _show(
                generate(
                    args.work,
                    args.out,
                    args.pseudo,
                    pw=args.pw,
                    jobs=args.jobs,
                    download=args.download,
                    inputs_only=args.inputs_only,
                )
            )
        elif args.command == "nonlinear":
            from .nonlinear import rerun

            _show(rerun(args.source, args.out, args.jobs, refine=args.refine))
            if args.plot:
                from .path_figure import render

                render(args.source, args.out)
        elif args.command == "inner":
            _show(inner.execute(args))
        elif args.command == "nuclear":
            _show(nuclear.execute(args))
        elif args.command == "tensor":
            _show(tensor_replay.execute(args))
        elif args.command == "coupled":
            _show(coupled_replay.execute(args))
        elif args.command == "frozen":
            _show(_frozen(args))
    except (ValueError, ArithmeticError, OSError, RuntimeError, ImportError) as exc:
        p.error(str(exc))
