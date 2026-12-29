"""High-precision audit of the direct 40-level crystal readout."""

import argparse
import csv
from pathlib import Path

from scipy import constants as sc
from threadpoolctl import threadpool_limits

from . import approach, coupled, inner, nonlinear, pair, shifted, study
from . import extended_replay as replay
from . import four_body as fb
from . import surface_transport as st
from .tensor_replay import CHANNELS
from .thermal_stability import KEY

DIGITS = 50


def _direct(mp, boundary, energy_ev):
    """One arbitrary-precision nuclear solution, with unit surface entrance value."""
    e = energy_ev / 10**6
    ch = st._channels(mp, boundary.J, boundary.release, e)
    d = st._derivative(mp, boundary, e)
    slope, flux, amp = st._react(mp, boundary.J, ch, boundary.radius, d)
    return (slope, *flux, *amp)


class Readout:
    """Interpolate the smooth local solution and check it off the interpolation grid."""

    def __init__(self, mp, surface):
        if not isinstance(surface, shifted.Response) or surface.radius != replay.RADIUS:
            raise ValueError("expected a 40 fm local nuclear expansion")
        self.mp = mp
        self.j = surface.J
        self.width = 2 + self.j
        self.release = tuple(mp.mpf(float(x)) * 10**6 for x in surface.release)
        probes = [mp.mpf(x) for x in (0, 9, 23, 40, 50, 59, 78, 94, 100)]
        exact = [_direct(mp, surface, e) for e in probes]
        for size in (24, 36):
            angles = [mp.pi * (2 * i + 1) / (2 * size) for i in range(size)]
            self.nodes = [50 * (1 + mp.cos(a)) for a in angles]
            self.weights = [(-1) ** i * mp.sin(a) for i, a in enumerate(angles)]
            self.values = [_direct(mp, surface, e) for e in self.nodes]
            self.columns = list(zip(*self.values, strict=True))
            self.error = max(
                abs(a / b - 1)
                for e, row in zip(probes, exact, strict=True)
                for a, b in zip(self(e), row, strict=True)
            )
            if self.error < mp.mpf(10) ** -DIGITS:
                return
        raise ArithmeticError("unresolved interpolation of the nuclear solution")

    def __call__(self, energy_ev):
        if not 0 <= energy_ev <= 100:
            raise ValueError("local nuclear energy outside the archive")
        if energy_ev in self.nodes:
            return self.values[self.nodes.index(energy_ev)]
        w = [a / (energy_ev - x) for a, x in zip(self.weights, self.nodes, strict=True)]
        denom = self.mp.fsum(w)
        return tuple(self.mp.fdot(w, col) / denom for col in self.columns)


def _contraction(mp, amplitudes, density):
    """Tr(A ρ A†) by channel, including every off-diagonal element of ρ."""
    n = len(density)
    if density.shape != (n, n) or any(len(a) != n for a in amplitudes):
        raise ValueError("incompatible density and amplitude dimensions")
    d = [[mp.mpc(float(x.real), float(x.imag)) for x in row] for row in density]
    events, diagonal, residual = [], [], mp.zero
    for a in amplitudes:
        row = [mp.fdot(r, a, conjugate=True) for r in d]
        count = mp.fdot(a, row)
        if (
            not mp.isfinite(count)
            or count.real <= 0
            or abs(count.imag) > count.real * mp.mpf("1e-8")
        ):
            raise ArithmeticError("invalid integrated probability")
        events.append(count.real)
        diagonal.append(mp.fsum(abs(z) ** 2 * d[i][i].real for i, z in enumerate(a)))
        residual = max(residual, abs(count.imag / count.real))
    return events, diagonal, residual


def _thermal(mp, amplitudes, energies, temperature):
    kT = mp.mpf(float(sc.k)) * temperature / mp.mpf(float(sc.eV))
    if kT <= 0:
        raise ValueError("expected positive temperature")
    w = [mp.exp((energies[0] - e) / kT) for e in energies]
    z = mp.fsum(w)
    return [mp.fdot(w, [abs(x) ** 2 for x in a]) / z for a in amplitudes]


def _reference(mp, value, log10):
    """Relative error against a positive quantity archived in log10 units."""
    err = abs(value / mp.power(10, mp.mpf(log10)) - 1)
    if not mp.isfinite(err):
        raise ArithmeticError("nonfinite archive comparison")
    return err


def _levels(mp, record, state, levels, models):
    c = mp.mpf(float(fb.KAPPA[0])) / (mp.mpf(float(pair._KINETIC)) * 10**4)
    speed = mp.mpf(float(sc.hbar)) * 10**25 / mp.mpf(float(pair._MU))
    potential = mp.mpf(float(inner.Surface(record, "direct").finite(state.radius * 1e-5)))
    amplitudes = [[] for _ in CHANNELS]
    loss_error = rate_error = phase_error = slope_error = mp.zero
    energies = [mp.mpf(float(x)) for x in state.energies_ev]
    for i, (energy, row) in enumerate(zip(energies, levels, strict=True)):
        if float(row["e_ev"]) != state.energies_ev[i]:
            raise ValueError("cached energy differs from level table")
        local = energy - potential
        lu, lp, lq = (mp.mpf(float(x)) for x in state.transfer[:, i])
        for model in models:
            j, n = model.j, model.width
            for field, x in zip(("u_match", "P", "Q_fm"), (lu, lp, lq), strict=True):
                if float(row[f"ln_j{j}_{field}"]) != x:
                    raise ValueError("cached transfer differs from level table")
            if abs(local - float(row[f"local_j{j}_ev"])) > mp.mpf("1e-12"):
                raise ValueError("local energy differs from level table")
            values = model(local)
            slope = c * values[0]
            loss = [c * x for x in values[1 : n + 1]]
            out = values[n + 1 :]
            if slope.real < 0 or abs(mp.fsum(loss) / slope.imag + 1) > mp.mpf("1e-45"):
                raise ArithmeticError("unresolved flux at the local energy")
            slope_error = max(slope_error, abs(slope.real / mp.mpf(row[f"L_j{j}_real_fm_inv"]) - 1))
            base = mp.sqrt((2 * j + 1) * speed / 9) * mp.exp(lu - lq) / (mp.exp(lp - lq) + slope)
            for k, (v, b) in enumerate(zip(out, loss, strict=True), start=j):
                channel = CHANNELS[k]
                a = base * mp.sqrt(b) * v / abs(v)
                amplitudes[k].append(a)
                rate_error = max(rate_error, _reference(mp, abs(a) ** 2, row[f"log10_{channel}_s"]))
                phase_error = max(
                    phase_error,
                    abs(mp.arg(a * mp.exp(-mp.j * mp.mpf(row[f"phase_{channel}_rad"])))),
                )
                loss_error = max(loss_error, abs(b / mp.mpf(row[f"loss_{channel}_fm_inv"]) - 1))
    return (
        energies,
        amplitudes,
        dict(
            max_slope_relative=float(slope_error),
            max_level_rate_relative=float(rate_error),
            max_phase_error_rad=float(phase_error),
            max_loss_relative=float(loss_error),
        ),
    )


def _account(mp, counts, release, ref, *, work=None):
    driven = work is not None
    suffix = "" if driven else "_s"
    p, n = mp.fsum(counts[::2]), mp.fsum(counts[1::2])
    total = p + n
    output = p * release[0] + n * release[1]
    row = dict(
        proton=mp.nstr(p, DIGITS),
        neutron=mp.nstr(n, DIGITS),
        total=mp.nstr(total, DIGITS),
        output=mp.nstr(output, DIGITS),
        gain=None,
        max_partial_relative=float(
            max(
                _reference(mp, a, ref["log10_" + ch + suffix])
                for ch, a in zip(CHANNELS, counts, strict=True)
            )
        ),
        max_branch_relative=float(
            max(_reference(mp, x, ref["log10_" + ch + suffix]) for ch, x in (("p", p), ("n", n)))
        ),
        total_relative=float(
            _reference(mp, total, ref["log10_events" if driven else "log10_rate_s"])
        ),
        output_relative=float(_reference(mp, output, ref["log10_output_ev" + suffix])),
        gain_relative=None,
        max_spin_gain_relative=None,
    )
    if driven:
        if work <= 0:
            raise ValueError("nonpositive drive work")
        row["gain"] = mp.nstr(output / work, DIGITS)
        row["gain_relative"] = float(_reference(mp, output / work, ref["log10_gain"]))
        row["max_spin_gain_relative"] = float(
            max(
                _reference(
                    mp, mp.fdot(release * (len(group) // 2), group) / work, ref[f"log10_j{j}_gain"]
                )
                for j, group in ((0, counts[:2]), (2, counts[2:]))
            )
        )
    return row


def _group(source, filename, index):
    result = {}
    with (source / filename).open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["variant"] != "direct":
                continue
            key = tuple(row[k] for k in KEY)
            group = result.setdefault(key, {})
            value = float(row[index])
            if value in group:
                raise ValueError(f"duplicate row in {filename}")
            group[value] = row
    return result


def _batch(args):
    source, tasks = args
    plan, mesh = study.Plan(), nonlinear.Mesh()
    mp = st._context(DIGITS)
    models = [Readout(mp, bd) for bd in coupled.load(source / "scattering/primary.npz")]
    release = models[0].release
    if release != models[1].release:
        raise ValueError("inconsistent release pair")
    comparison = dict(digits=DIGITS, check_relative=float(max(m.error for m in models)))
    rows = []
    for record, state, identity, lv, th, dr in tasks:
        energies, amplitude, diagnostics = _levels(
            mp, record, state, [lv[i] for i in range(mesh.levels)], models
        )
        common = identity | comparison | diagnostics
        passive = {}
        for temp in plan.temperatures_k:
            rates = _thermal(mp, amplitude, energies, temp)
            passive[temp] = rates
            rows.append(
                dict(
                    **common,
                    mode="thermal",
                    temperature_k=temp,
                    phase_deg=None,
                    **_account(mp, rates, release, th[temp]),
                    max_imaginary_fraction=None,
                    diagonal_gain_relative=None,
                    baseline_relative=None,
                )
            )
        for phase in plan.phases_deg:
            d, info = state.observe(phase)
            ref = dr[phase]
            if (
                any(info[k] != float(ref[k]) for k in replay.FIELDS)
                or float(ref["temperature_k"]) != plan.drive_temperature_k
            ):
                raise ValueError("inconsistent cached drive")
            counts, diagonal, residual = _contraction(mp, amplitude, d)
            work = mp.mpf(info["positive_work_ev"])
            duration = mp.mpf(info["duration_fs"]) / 10**15
            baseline = duration * mp.fsum(passive[plan.drive_temperature_k])
            diagonal_gain = mp.fdot(release * 3, diagonal) / work
            rows.append(
                dict(
                    **common,
                    mode="driven",
                    temperature_k=plan.drive_temperature_k,
                    phase_deg=phase,
                    **_account(mp, counts, release, ref, work=work),
                    max_imaginary_fraction=float(residual),
                    diagonal_gain_relative=float(
                        _reference(mp, diagonal_gain, ref["log10_diagonal_gain"])
                    ),
                    baseline_relative=float(_reference(mp, baseline, ref["log10_baseline_events"])),
                )
            )
    return rows


def audit(
    source, cache, *, electronic=Path("results/inner"), outer=Path("results/nonlinear"), jobs=1
):
    if jobs < 1:
        raise ValueError("expected at least one worker")
    source, cache = Path(source), Path(cache)
    plan, mesh = study.Plan(), nonlinear.Mesh()
    levels = _group(source, "levels.csv", "level")
    thermal = _group(source, "thermal.csv", "temperature_k")
    driven = _group(source, "driven.csv", "phase_deg")
    items = []
    for task in approach.datasets():
        record = inner.load_path(electronic, outer, task)
        fp = replay._key(record, "direct", mesh)
        state = replay.Trajectory.load(cache / (fp + ".npz"), mesh)
        steps = mesh.steps_for_gap(state.energies_ev[1] - state.energies_ev[0])
        identity = dict(
            **inner._identity(record),
            variant="direct",
            levels=mesh.levels,
            dx_a=mesh.dx_a,
            steps=steps,
        )
        key = tuple(str(identity[k]) for k in KEY)
        lv, th, dr = (table.pop(key) for table in (levels, thermal, driven))
        if (
            set(lv) != set(range(mesh.levels))
            or set(th) != set(plan.temperatures_k)
            or set(dr) != set(plan.phases_deg)
        ):
            raise ValueError("incomplete primary settings")
        items.append((record, state, identity, lv, th, dr))
    if levels or thermal or driven or not items:
        raise ValueError("unmatched direct paths")
    # Build each high-precision interpolant only once per worker.
    workers = min(len(items), jobs)
    groups = [
        (source, items[len(items) * i // workers : len(items) * (i + 1) // workers])
        for i in range(workers)
    ]
    return [r for batch in inner._map(_batch, groups, workers) for r in batch]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("results/paired/expanded"))
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    with threadpool_limits(limits=1):
        rows = audit(args.source, args.cache, jobs=args.jobs)
    out = args.out or args.source / "precision_audit.csv"
    out.parent.mkdir(exist_ok=True, parents=True)
    study.save_csv(out, rows)
    print(f"{len(rows)} direct settings checked in {DIGITS} digits")
    for key in rows[0]:
        if key.endswith(("_relative", "_rad", "_fraction")):
            print(key, max(r[key] for r in rows if r[key] is not None))


if __name__ == "__main__":
    main()
