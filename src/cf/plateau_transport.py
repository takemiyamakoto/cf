"""Check freezing the direct crystal potential and changing the readout radius.

The finite-potential survey uses the interpolated archive. The optional
native comparison keeps each trajectory fixed and changes the point where
the crystal and nuclear Hamiltonians meet. It includes the different kinetic
and Coulomb constants on the two sides, the local energy, product phases
and the exterior transfer discretization. Percentages are absolute changes
relative to the response moved to 40 fm.
"""

import argparse
import math
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import (
    approach,
    channel_stability,
    coupled,
    dynamics,
    extended_replay,
    exterior,
    inner,
    nonlinear,
    nuclear,
    pair,
    study,
    surface_transport,
    tensor_replay,
)
from . import four_body as fb
from .inner_figure import _read
from .plateau_study import RADII


def _transfer_bound(span):
    """Bound the absolute induced infinity norm error for the D–D shell.

    For t=(r-40 fm)/d, d=4 fm, the state is (u, du/dt). Its system matrix
    has off-diagonal entries 1 and d²(V-E)/κ. Holding the mass and charge
    fixed, freezing the finite potential changes only the latter by at most
    ε=d² span/κ. If both matrix norms are <=M, variation of constants gives
    ||ΔT|| <= ε exp(M) on the unit interval, in either direction. Use the
    less favorable constants and the whole 0–100 eV local energy window.
    This does not bound rate errors or uncertainty in the electronic knots.
    """
    kappa = min(fb.KAPPA[0] * 1e6, pair._KINETIC * 1e10)  # eV fm²
    charge = max(fb.CHARGE[0] * 1e6, pair._COULOMB * 1e5)  # eV fm
    scale = (RADII[-1] - RADII[0]) ** 2 / kappa
    norm = max(1.0, scale * (charge / RADII[0] + 100 + span))
    return scale * span * math.exp(norm)


def survey(record):
    """Measure the complete range of the direct Hermite curve on the shell."""
    surface = inner.Surface(record, "direct")
    grid = np.array(RADII) * 1e-5
    # Include knots and stationary points in case a cubic turns inside the shell.
    curve = surface.curve
    candidates = np.r_[curve.x, curve.derivative().roots(extrapolate=False)]
    inside = candidates[(grid[0] < candidates) & (candidates < grid[-1])]
    values = surface.finite(np.r_[grid, inside])
    if not np.isfinite(values).all():
        raise ValueError("nonfinite shell potential")
    span = float(np.ptp(values))
    return dict(
        **inner._identity(record),
        variant=surface.variant,
        **{f"finite_{r}_ev": float(values[i]) for i, r in enumerate(RADII)},
        span_ev=span,
        max_delta_from_40_ev=float(np.max(abs(values - values[0]))),
        span_over_min_coulomb=span / (inner.C / grid[-1]),
        dd_transfer_bound_inf=_transfer_bound(span),
    )


def _models(scattering, native_dir):
    scans = [r for r in _read(scattering / "sequence.csv") if r["series"] == "join"]
    if sorted(int(r["size"]) for r in scans) != list(RADII):
        raise ValueError("expected one model at each native radius")
    models = {}
    for row in scans:
        r, name = int(row["size"]), row["case"]
        native = coupled.load(native_dir / f"r{r}.npz")
        moved = coupled.load(scattering / f"{name}.npz")
        for a, b in zip(native, moved, strict=True):
            if (
                a.radius != r
                or b.radius != extended_replay.RADIUS
                or not np.array_equal(a.release, b.release)
            ):
                raise ValueError("incompatible native and moved models")
            check = surface_transport.relocate(a)
            if not np.allclose(check.coefficients, b.coefficients, atol=0, rtol=1e-11):
                raise ValueError("moved response differs from the native solution")
        models[r] = name, native, moved
    return models


def _readout(models, state, surface, transfers):
    matches = [tensor_replay._match(b, surface, state, transfers, quintet=b.J == 2) for b in models]
    amplitude = np.vstack([m.amplitude for m in matches])
    plan = study.Plan()
    driven = np.stack([nuclear.events(amplitude, state.observe(p)[0]) for p in plan.phases_deg])
    thermal = np.stack(
        [abs(amplitude) ** 2 @ dynamics.gibbs(state.energies_ev, t) for t in plan.temperatures_k]
    )
    return driven, thermal


def _changes(native, moved, release):
    """Compare partial and total rates at fixed work and pulse duration."""
    (a, t), (b, u) = native, moved
    if (
        any(
            x.ndim != 2 or x.shape[1] != 6 or not np.isfinite(x).all() or np.any(x <= 0)
            for x in (a, b, t, u)
        )
        or a.shape != b.shape
        or t.shape != u.shape
    ):
        raise ValueError("expected matched positive six-channel readouts")

    def worst(x, y):
        return 100 * float(np.max(np.abs(x / y - 1)))

    # Each pair of columns is ordered proton, neutron. Gains have the same
    # positive-work denominator in both readouts and use the same releases.
    q = np.tile(release, 3)
    return dict(
        drives=len(a),
        temperatures=len(t),
        max_driven_events_change_pct=worst(a.sum(axis=1), b.sum(axis=1)),
        max_driven_gain_change_pct=worst(a @ q, b @ q),
        max_driven_j0_gain_change_pct=worst(a[:, :2] @ q[:2], b[:, :2] @ q[:2]),
        max_driven_j2_gain_change_pct=worst(a[:, 2:] @ q[2:], b[:, 2:] @ q[2:]),
        max_driven_partial_change_pct=worst(a, b),
        max_thermal_rate_change_pct=worst(t.sum(axis=1), u.sum(axis=1)),
        max_thermal_partial_change_pct=worst(t, u),
    )


def _rate_rows(record, state, name, radius, native, mesh):
    """Read all settings at the microscopic join with no relocation."""
    plan = study.Plan()
    info = dict(
        **inner._identity(record),
        variant="direct",
        case=name,
        native_fm=radius,
        levels=mesh.levels,
        dx_a=mesh.dx_a,
        steps=mesh.steps_for_gap(state.energies_ev[1] - state.energies_ev[0]),
    )
    for phase, events in zip(plan.phases_deg, native[0], strict=True):
        duration = state.observe(phase)[1]["duration_fs"]
        yield dict(
            **info,
            mode="driven",
            phase_deg=phase,
            temperature_k=plan.drive_temperature_k,
            **tensor_replay._totals(events / (duration * 1e-15), rates=True),
        )
    for temperature, rates in zip(plan.temperatures_k, native[1], strict=True):
        yield dict(
            **info,
            mode="thermal",
            phase_deg="",
            temperature_k=temperature,
            **tensor_replay._totals(rates, rates=True),
        )


def _native_rows(record, models, cache, *, rates=None):
    mesh = nonlinear.Mesh()
    key = extended_replay._key(record, "direct", mesh)
    state = extended_replay.Trajectory.load(cache / f"{key}.npz", mesh)
    surface = inner.Surface(record, "direct")
    # The cache stores the 40 fm transfer. Rebuild the same outer wave and
    # recompute the Numerov columns for each native matching radius.
    spectrum, _, _ = nonlinear.spectrum(surface, mesh)
    transfers = {r: exterior.transport(spectrum, surface, r) for r in RADII}
    if not np.allclose(
        spectrum.energies_ev, state.energies_ev, rtol=0, atol=1e-10
    ) or not np.allclose(transfers[state.radius], state.transfer, rtol=0, atol=1e-9):
        raise ValueError("recomputed spectrum or transfer differs from the cached trajectory")
    transfers[state.radius] = state.transfer
    for radius in RADII:
        name, native, moved = models[radius]
        values = _readout(native, state, surface, transfers)
        if rates is not None:
            rates.extend(_rate_rows(record, state, name, radius, values, mesh))
        yield dict(
            **inner._identity(record),
            variant="direct",
            case=name,
            native_fm=radius,
            moved_fm=state.radius,
            **_changes(
                values,
                _readout(moved, state, surface, transfers),
                native[0].release,
            ),
        )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("results/inner"))
    parser.add_argument("--outer", type=Path, default=Path("results/nonlinear"))
    parser.add_argument("--out", type=Path, default=Path("results/plateau"))
    parser.add_argument("--native", action="store_true", help="also compare native readouts")
    parser.add_argument("--scattering", type=Path, help="default OUT/expanded/scattering")
    parser.add_argument("--native-dir", type=Path, help="default SCATTERING/native")
    parser.add_argument("--cache", type=Path, help="existing extended_replay trajectory cache")
    args = parser.parse_args(argv)
    if args.native and not args.cache:
        parser.error("--native requires --cache")
    records = [inner.load_path(args.source, args.outer, t) for t in approach.datasets()]
    if len(records) != 45 or len({nonlinear._label(r) for r in records}) != len(records):
        raise ValueError("expected 45 distinct crystal paths")
    args.out.mkdir(parents=True, exist_ok=True)
    study.save_csv(args.out / "transport.csv", [survey(r) for r in records])
    if args.native:
        scattering = args.scattering or args.out / "expanded/scattering"
        with threadpool_limits(limits=1):
            models = _models(scattering, args.native_dir or scattering / "native")
            rates = []
            rows = [
                row for r in records for row in _native_rows(r, models, args.cache, rates=rates)
            ]
        scans = {"join": [(r, models[r][0]) for r in RADII]}
        checks = []
        for mode in ("driven", "thermal"):
            subset = [r for r in rates if r["mode"] == mode]
            checks.extend(channel_stability.summarize(mode, subset, scans)[0])
        study.save_csv(args.out / "native_rates.csv", rates)
        study.save_csv(args.out / "native_channels.csv", checks)
        study.save_csv(args.out / "native_transport.csv", rows)


if __name__ == "__main__":
    main()
