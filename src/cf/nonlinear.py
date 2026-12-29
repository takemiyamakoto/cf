"""Vibrations on self-consistent constrained D–D free energy surfaces.

The input already contains all ion–ion and electronic terms. Only the rigid
environment, interpolation and the unsampled region need a model.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline

from . import approach, dynamics, pair, study

VARIANTS = ("direct", "molecule", "early_join", "quartic", "soft", "stiff")
C = pair._COULOMB
MAX_STEP_FS = 10.0


class Surface:
    """Constrained free energy per conventional cell, one moving pair per cell."""

    def __init__(self, record, variant="direct", molecule=None):
        if variant not in VARIANTS or (variant == "molecule" and molecule is None):
            raise ValueError("unknown variation or missing molecular comparison")
        self.variant = variant
        self.correction = molecule if variant == "molecule" else None
        self.reference = float(record["reference_a"])
        self.mirror = record["material"] in ("PdD", "PdD075")
        r, v, g = np.array(
            sorted((p["r_a"], p["delta_ev"], p["gradient_ev_a"]) for p in record["points"]), float
        ).T
        if not np.isfinite([r, v, g]).all() or np.any(np.diff(r) <= 0) or min(r) <= 0:
            raise ValueError("need distinct, positive radii and finite energies and forces")
        k = int(np.argmin(abs(r - self.reference)))
        if abs(r[k] - self.reference) > 1e-7 or abs(v[k]) > 1e-6 or k < 5 or len(r) - k < 3:
            raise ValueError("missing compressed, reference or extended configurations")
        # Inversion about either octahedral site in the Pd conventional cell
        # maps +dr to -dr. Use paired calculations as a symmetry check.
        if self.mirror:
            a = np.arange(k + 1, len(r))
            b = 2 * k - a
            if (
                max(abs(r[a] + r[b] - 2 * r[k])) > 1e-6
                or max(abs(v[a] - v[b])) > 0.001
                or max(abs(g[a] + g[b])) > 0.02
                or abs(g[k]) > 0.01
            ):
                raise ValueError("broken Pd inversion along the chosen path")
            g[k] = 0.0
            v[b] = (v[b] + v[a]) / 2
            g[b] = (g[b] - g[a]) / 2
            r, v, g = r[: k + 1], v[: k + 1], g[: k + 1]
            j = int(np.argmin(abs(r - 1.10)))
            self.outer = 2 * r[k] - r[j]
            self.vout = v[j]
            self.gout = -g[j]
            curvature = (g[j + 1] - g[j]) / (r[j + 1] - r[j])
        else:
            self.outer = r[-1]
            self.vout = v[-1]
            self.gout = g[-1]
            curvature = (g[-1] - g[-2]) / (r[-1] - r[-2])
        if curvature <= 0 or self.gout <= 0:
            raise ValueError("sample further on the extension side to find a confining wall")
        self.stiffness = curvature * {"soft": 0.5, "stiff": 2.0}.get(variant, 1.0)
        start = np.searchsorted(r, 0.59) if variant == "early_join" else 0
        self.inner = r[start]
        # Interpolate the finite remainder and its force, retaining point charge exactly.
        w = v - C / r
        slope = g + C / r**2
        self.w0 = w[start]
        self.g0 = slope[start]
        self.curve = CubicHermiteSpline(r[start:], w[start:], slope[start:], extrapolate=False)

    def __call__(self, r_a):
        r = np.asarray(r_a, float)
        if not np.isfinite(r).all() or np.any(r <= 0):
            raise ValueError("positive radii are required")
        x = np.minimum(r, self.outer)
        if self.mirror:
            x = np.minimum(x, 2 * self.reference - x)
        p = 4 if self.variant == "quartic" else 2
        a = self.inner
        y = np.clip(x, a, self.curve.x[-1])
        core = self.w0 + (a * self.g0 / p) * ((np.minimum(x, a) / a) ** p - 1.0)
        value = C / x + np.where(x < a, core, self.curve(y))
        dr = np.maximum(r - self.outer, 0.0)
        value = np.where(dr > 0, self.vout + dr * (self.gout + 0.5 * self.stiffness * dr), value)
        if self.correction is not None:
            # Apply on both inversion-related sides of the palladium well.
            # The correction vanishes at 1.50 Å and above. Beyond the mirrored
            # branch, continue its endpoint tangent with the confining wall.
            value += self.correction(x)
            if self.mirror:
                value -= dr * self.correction(2 * self.reference - self.outer, 1)
        return value


@dataclass(frozen=True)
class Mesh:
    levels: int = 40
    dx_a: float = 0.003
    steps: int = 40

    def steps_for_gap(self, gap_ev):
        """Resolve long carrier periods while preserving the refinement ratio."""
        if not math.isfinite(gap_ev) or gap_ev <= 0:
            raise ValueError("a finite positive transition energy is required")
        period_fs = 2 * math.pi * dynamics.HBAR / gap_ev
        if type(self.steps) is not int or not 12 <= self.steps <= 4096:
            raise ValueError("invalid steps per cycle")
        steps = self.steps
        target_fs = MAX_STEP_FS * min(1.0, Mesh.steps / steps)
        while period_fs > target_fs * steps:
            steps *= 2
            if steps > 4096:
                raise ValueError("transition too slow for the time grid")
        return steps


def spectrum(potential, mesh=Mesh()):
    # This quantum only sets numerical domain and eigenvector initialization.
    # The entire potential and all actual transition energies come from the path.
    # Resolve small splittings independently of that domain scale. Require
    # a gap at least 1,000 times the absolute eigensolver residual limit.
    s = pair._states(
        potential, potential.reference, 0.025, mesh.levels, mesh.dx_a, gap_floor_ev=1.0e-5
    )
    norm_error = float(np.max(np.abs(s.psi @ s.psi.T * s.dx_a - np.eye(mesh.levels))))
    if norm_error > 1e-6 or np.max(np.abs(s.psi[:, -2:])) > 1e-6:
        raise ArithmeticError("check eigenvectors or extend the radial domain")
    # Detect underflow of the numerical eigenvector at the matching point
    # in multi-well potentials with possible near-degenerate states.
    first = np.argmax(s.potential_ev[None, :] < s.energies_ev[:, None], axis=1)
    match = s.psi[np.arange(mesh.levels), first - 1] / np.max(abs(s.psi), axis=1)
    if min(match) < 1.0e-7:
        raise ArithmeticError("unreliable amplitude at the inner turning point")
    return s, norm_error, float(min(match))


def run(record, variant="direct", molecule=None, mesh=Mesh(), *, potential=None):
    """At each strain and orbit, retune the carrier to the actual first gap."""
    if potential is None:
        potential = Surface(record, variant, molecule)
    s, norm_error, match_min = spectrum(potential, mesh)
    # A nearly degenerate doublet can make a fixed count of samples per
    # carrier cycle much too coarse for the higher transitions and the bath.
    steps = mesh.steps_for_gap(s.energies_ev[1] - s.energies_ev[0])
    base = dict(
        material=record["material"],
        strain=record["strain"],
        bond="%d-%d" % tuple(record["pair"]),
        multiplicity=record["multiplicity"],
        mesh=record["mesh"],
        variant=variant,
        levels=mesh.levels,
        dx_a=mesh.dx_a,
        steps=steps,
        distance_a=record["reference_a"],
        gap_mev=1000 * (s.energies_ev[1] - s.energies_ev[0]),
        ground_ev=s.energies_ev[0],
        orthogonality_error=norm_error,
        match_min=match_min,
    )
    thermal = []
    plan = study.Plan()
    for t in plan.temperatures_k:
        occ = dynamics.gibbs(s.energies_ev, t)
        density = occ @ (s.psi**2) * s.dx_a
        thermal.append(
            dict(
                **base,
                temperature_k=t,
                log10_rate_s=pair.thermal_log10_rate(s, t),
                edge_contact_fraction=study.thermal_tail(s, t),
                mean_a=density @ s.x_a,
                beyond_outer_prob=density[s.x_a > potential.outer].sum(),
            )
        )
    driven = []
    for phase in plan.phases_deg:
        drive = dynamics.Drive(
            temperature_k=plan.drive_temperature_k,
            phase_deg=phase,
            coupling=plan.couplings[0],
            steps_per_cycle=steps,
            relaxation_fs=plan.relaxation_fs,
            dephasing_fs=plan.dephasing_fs,
        )
        trace = dynamics.propagate(s, drive)
        summary = trace.summary()
        baseline = pair.thermal_log10_rate(s, drive.temperature_k) + math.log10(
            summary["duration_fs"] * 1e-15
        )
        summary.update(study.incremental(summary, baseline))
        driven.append(
            dict(
                **base,
                temperature_k=drive.temperature_k,
                coupling=drive.coupling,
                phase_deg=phase,
                **summary,
            )
        )
    return thermal, driven


def load_path(source, task, *, verify=False):
    """Read an archive. Optionally rederive each energy and force from the XML."""
    from zipfile import ZipFile

    label, mesh, name, c, strain, bond, count = task
    folder = Path(source) / label / name
    data = json.loads((folder / "surface.json").read_text())
    charge = json.loads((folder / "charge.json").read_text())
    identity = (c.name, strain, list(bond), count, mesh)
    if tuple(data[k] for k in ("material", "strain", "pair", "multiplicity", "mesh")) != identity:
        raise ValueError("incorrect path identity")
    if verify:
        with ZipFile(folder / "pw.zip") as zipped:
            raw = approach.surface(c, bond, strain, count, mesh, zipped.read)
        if raw != data:
            raise ValueError("surface differs from raw solver output")
    rows = []
    if charge["pair"] != data["pair"] or charge["reference"] != 0:
        raise ValueError("wrong charge profile")
    reference = data["points"][0]
    for point, field, r in zip(
        data["points"], charge["points"], approach.radii(c.atoms.get_distance(*bond)), strict=True
    ):
        if (
            abs(point["r_a"] - r) > 1.0e-7
            or abs(field["distance_a"] - r) > 1.0e-7
            or abs(field["integrated_e"] - field["electrons"]) > 1.0e-5
            or abs(
                point["delta_ev"]
                - (point["energy_ha"] - reference["energy_ha"]) * approach.qe.HA_EV
            )
            > 1.0e-8
        ):
            raise ValueError("inconsistent radius, density or energy")
        delta_bare = C * (1 / r - 1 / data["reference_a"])
        delta_ewald = (point["ewald_ha"] - reference["ewald_ha"]) * approach.qe.HA_EV
        rows.append(
            dict(
                material=c.name,
                strain=strain,
                bond="%d-%d" % bond,
                multiplicity=count,
                mesh=mesh,
                reference_a=data["reference_a"],
                r_a=r,
                delta_ev=point["delta_ev"],
                gradient_ev_a=point["gradient_ev_a"],
                bare_change_ev=delta_bare,
                remainder_change_ev=point["delta_ev"] - delta_bare,
                ewald_change_ev=delta_ewald,
                non_ewald_change_ev=point["delta_ev"] - delta_ewald,
                scf_error_ha=point["scf_error_ha"],
                scf_steps=point["scf_steps"],
                **{k: v for k, v in field.items() if k != "distance_a"},
            )
        )
    return data, rows


def run_path(record, source):
    from threadpoolctl import threadpool_limits

    from .hydrogen_check import correction

    molecule = correction(Path(source) / "molecule")
    thermal, driven = [], []
    with threadpool_limits(limits=1):
        for variant in VARIANTS:
            t, d = run(record, variant, molecule)
            thermal += t
            driven += d
    return thermal, driven


def _key(row):
    return row["material"], row["strain"], row["bond"], row["mesh"]


def _label(record):
    return record["material"], record["strain"], "%d-%d" % tuple(record["pair"]), record["mesh"]


def _refine(records, driven):
    """Refine the leading, largest edge, and most sensitive electronic mesh cases."""
    from threadpoolctl import threadpool_limits

    direct = [r for r in driven if r["variant"] == "direct"]
    selected = {
        _key(max(direct, key=lambda r: r[m])) for m in ("log10_gain", "max_edge_contact_fraction")
    }
    selected.update(_key(r) for r in direct if r["mesh"] == 4 or r["steps"] > Mesh.steps)
    fine = {_key(d)[:3]: d["mesh"] for d in direct if d["mesh"] > 2}
    preferred = [d for d in direct if d["mesh"] == fine.get(_key(d)[:3], 2)]
    selected.add(_key(max(preferred, key=lambda d: d["log10_gain"])))
    rows = []
    for rec in records:
        if _label(rec) not in selected:
            continue
        rows.extend(d for d in direct if _key(d) == _label(rec))
        with threadpool_limits(limits=1):
            rows.extend(run(rec, mesh=Mesh(64, 0.0015, 160))[1])
    return rows


def aggregate(points, thermal, driven, out, refined=()):
    from dataclasses import asdict
    from importlib.metadata import version

    from .barrier import summarize
    from .screening import _results

    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    study.save_csv(out / "points.csv", points)
    grounds = {_key(row): row["ground_ev"] for row in thermal if row["variant"] == "direct"}
    checks = [
        summarize([p for p in points if _key(p) == key], energy) for key, energy in grounds.items()
    ]
    study.save_csv(out / "barrier.csv", checks)
    study.save_csv(out / "thermal.csv", thermal)
    study.save_csv(out / "driven.csv", driven)
    fine = {_key(d)[:3]: d["mesh"] for d in driven if d["mesh"] > 2}
    preferred = [d for d in driven if d["mesh"] == fine.get(_key(d)[:3], 2)]
    direct = [d for d in preferred if d["variant"] == "direct"]
    leaders = []
    for material in sorted({d["material"] for d in direct}):
        leaders.append(
            max((d for d in direct if d["material"] == material), key=lambda x: x["log10_gain"])
        )
    leaders.sort(key=lambda x: -x["log10_gain"])
    study.save_csv(out / "leaders.csv", leaders)
    table = {v: _results([d for d in preferred if d["variant"] == v]) for v in VARIANTS}
    summary = dict(
        electronic_points=len(points),
        paths=len({_key(d) for d in driven}),
        mesh_settings=asdict(Mesh()),
        max_step_fs=MAX_STEP_FS,
        variants=table,
        all_rows=_results(driven),
        all_direct=_results([d for d in driven if d["variant"] == "direct"]),
        reference_mesh_direct=_results(
            [d for d in driven if d["mesh"] == 2 and d["variant"] == "direct"]
        ),
        thermal_rows=len(thermal),
        max_thermal_edge=max(t["edge_contact_fraction"] for t in thermal),
        max_outer_probability=max(t["beyond_outer_prob"] for t in thermal),
        max_scf_error_ha=max(p["scf_error_ha"] for p in points),
        max_charge_error_e=max(abs(p["integrated_e"] - p["electrons"]) for p in points),
        versions={pkg: version(pkg) for pkg in ("ase", "numpy", "scipy", "spglib")},
    )
    if refined:
        study.save_csv(out / "refinement.csv", refined)
        values = {(_key(d), d["phase_deg"]): d["log10_gain"] for d in refined if d["levels"] == 40}
        summary["refinement"] = dict(
            pairs=len(values),
            max_abs_log10_gain_difference=max(
                abs(d["log10_gain"] - values[_key(d), d["phase_deg"]])
                for d in refined
                if d["levels"] == 64
            ),
        )
    study.save_json(out / "summary.json", summary)
    return summary


def rerun(source, out, jobs=1, *, refine=False):
    from concurrent.futures import ProcessPoolExecutor
    from functools import partial

    records, points = [], []
    for task in approach.datasets():
        data, rows = load_path(source, task)
        records.append(data)
        points.extend(rows)
    work = partial(run_path, source=source)
    if jobs == 1:
        results = list(map(work, records))
    else:
        with ProcessPoolExecutor(max_workers=jobs) as workers:
            results = list(workers.map(work, records))
    t = [item for thermal, _ in results for item in thermal]
    d = [item for _, driven in results for item in driven]
    checks = _refine(records, d) if refine else []
    return aggregate(points, t, d, out, checks)
