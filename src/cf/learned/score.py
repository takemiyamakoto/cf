"""Score one setting with cf.

The objective is the log10 fusion energy *added by the drive* per unit of drive
work. The gross gain also credits the reactions that happen with no drive, so it
grows without limit as the work goes to zero. Subtracting the passive yield over
the same window removes that incentive. Both values are recorded.
"""

from __future__ import annotations

import functools
import hashlib
import math
import time
from dataclasses import dataclass
from pathlib import Path

from .. import dynamics, pair
from ..study import incremental
from .space import decode

LEVELS = (40, 64, 96)  # vibrational states, raised while the top states matter
CYCLE_STEPS = (40, 80, 160, 320)  # raised while a single force step is too large
DX_A = 0.003
MAX_EDGE = 0.01  # allowed share of contact from the highest states
MIN_CHANGE = 1e-8  # smallest resolved change of log10 yield caused by the drive


@dataclass(frozen=True)
class Score:
    """`gain` is None unless `status` is "ok"."""

    status: str
    gain: float | None = None  # log10 of added energy per unit work, the objective
    gross_gain: float | None = None  # log10 with passive reactions included
    log10_events: float | None = None
    log10_passive_events: float | None = None
    input_ev: float | None = None
    edge_fraction: float | None = None
    levels: int | None = None
    steps_per_cycle: int | None = None
    seconds: float | None = None

    @property
    def ok(self):
        return self.status == "ok"


def score(point, *, levels=LEVELS, cycle_steps=CYCLE_STEPS, dx_a=DX_A):
    """Calculate one grid point. A numerical failure is a status, never a value."""
    start = time.perf_counter()
    s = decode(point)
    done = functools.partial(_finish, start)
    finest = 0
    for n in levels:
        try:
            spectrum = pair.solve(s["distance_a"], s["quantum_mev"], s["screening_a"], n, dx_a=dx_a)
            for steps in cycle_steps[finest:]:
                try:
                    trace = dynamics.propagate(
                        spectrum,
                        dynamics.Drive(
                            temperature_k=s["temperature_k"],
                            coupling=s["coupling"],
                            detuning=s["detuning"],
                            phase_deg=s["phase_deg"],
                            steps_per_cycle=steps,
                        ),
                    )
                    break
                except ValueError as error:
                    if "under-resolved" not in str(error):
                        raise
                    finest = min(finest + 1, len(cycle_steps) - 1)
            else:
                return done("under-resolved drive", levels=n, steps_per_cycle=steps)
        except (ValueError, ArithmeticError) as error:
            return done(f"failed: {error}", levels=n)
        summary = trace.summary(1.0, 0.0)
        if summary["max_edge_contact_fraction"] <= MAX_EDGE:
            break
    passive = pair.thermal_log10_rate(spectrum, s["temperature_k"]) + math.log10(
        summary["duration_fs"] * 1e-15
    )
    added = incremental(summary, passive)
    if summary["max_edge_contact_fraction"] > MAX_EDGE:
        status = "too few levels"
    elif abs(added["log10_rate_boost"]) < MIN_CHANGE:
        status = "change unresolved"
    elif added["increment_sign"] < 0:
        status = "drive reduces yield"
    else:
        status = "ok"
    return done(
        status,
        gain=added["log10_abs_incremental_gain"] if status == "ok" else None,
        gross_gain=summary["log10_gain"],
        log10_events=summary["log10_events"],
        log10_passive_events=passive,
        input_ev=summary["input_ev"],
        edge_fraction=summary["max_edge_contact_fraction"],
        levels=n,
        steps_per_cycle=steps,
    )


def _finish(start, status, **values):
    return Score(status, **values, seconds=round(time.perf_counter() - start, 3))


@functools.cache
def version():
    """Identify the calculation, so stored scores from different code are not mixed."""
    digest = hashlib.sha256(repr((LEVELS, CYCLE_STEPS, DX_A, MAX_EDGE, MIN_CHANGE)).encode())
    for module in (pair, dynamics):
        digest.update(Path(module.__file__).read_bytes())
    digest.update(Path(__file__).read_bytes())
    return digest.hexdigest()[:12]
