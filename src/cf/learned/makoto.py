"""Fit, evaluate and minimize small integer functions with `kamotsu learn`.

The learner cannot call Python. It reads a table of integers, writes a Makoto
package that contains one checked function, and then searches that function. The
proof covers the generated code and its fit to the supplied rows. It says nothing
about settings outside the table.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import signal
import subprocess
from dataclasses import dataclass
from pathlib import Path

COST_SCALE = 100  # integer cost = -100 log10(gain), so lower is better
ITEM = "model::predict"
# Calls to the learned function per minimization. The command allows 1,024, but with
# 512 or more the exact learner's search took over a minute on some quadratics.
PROBES = 256
_WIDE = 10**8  # error budget that never rejects a fit


class LearnError(RuntimeError):
    """The learner refused, failed or ran out of time."""


@dataclass(frozen=True)
class Fit:
    architecture: str
    package: Path
    max_error: int  # largest error on the supplied rows, in cost units
    holdout_error: int | None = None  # None when the learner set no rows aside


def find_binary(path=None):
    """Use an explicit path, then CF_KAMOTSU, then PATH."""
    chosen = path or os.environ.get("CF_KAMOTSU") or shutil.which("kamotsu")
    if not chosen:
        raise LearnError("no kamotsu binary. Pass --kamotsu or set CF_KAMOTSU")
    found = Path(chosen).expanduser().resolve()
    if not found.is_file() or not os.access(found, os.X_OK):
        raise LearnError(f"{found} is not an executable file")
    return found


class Kamotsu:
    def __init__(self, binary, work, *, timeout=120.0, probes=PROBES):
        # Every package this class writes goes below `work`, and so does the proof cache.
        self.binary, self.work = Path(binary), Path(work).resolve()
        self.timeout, self.probes = timeout, probes
        self.work.mkdir(parents=True, exist_ok=True)

    @property
    def digest(self):
        with self.binary.open("rb") as stream:
            return hashlib.file_digest(stream, "sha256").hexdigest()

    def _run(self, *arguments):
        command = [str(self.binary), "--message-format", "json", *map(str, arguments)]
        env = os.environ | {"XDG_CACHE_HOME": str(self.work / "cache"), "KAMOTSU_JOBS": "1"}
        # A separate process group lets a timeout stop any helper the tool started.
        with subprocess.Popen(
            command,
            cwd=self.work,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            start_new_session=True,
        ) as process:
            try:
                out, err = process.communicate(timeout=self.timeout)
            except BaseException as error:
                os.killpg(process.pid, signal.SIGKILL)
                process.communicate()
                if isinstance(error, subprocess.TimeoutExpired):
                    raise LearnError(f"timeout after {self.timeout:g} s") from None
                raise
        messages = []
        for line in out.splitlines():
            try:
                messages.append(json.loads(line))
            except ValueError:
                continue
        messages = [m for m in messages if isinstance(m, dict)]
        if process.returncode:
            detail = [m["message"] for m in messages if m.get("severity") == "error"]
            detail = detail or [line for line in (err + out).splitlines() if line.strip()]
            raise LearnError(f"exit {process.returncode}: {detail[0] if detail else 'no message'}")
        return next((m["report"] for m in messages if m.get("kind") == "learn"), None)

    def fit(self, architecture, points, costs):
        """Learn cost from settings. `polynomial` uses the separate exact learner."""
        exact = architecture == "polynomial"
        package = self.work / architecture
        table = self.work / f"{architecture}.json"
        rows = [[[int(v) for v in p], int(c)] for p, c in zip(points, costs, strict=True)]
        if exact:
            # Quoted integers select the exact learner.
            data = [[[str(v) for v in p], str(c)] for p, c in rows]
        else:
            # Declared types keep unseen but allowed settings representable.
            data = {
                "input_types": ["i32"] * len(rows[0][0]),
                "output_type": "i32",
                "examples": rows,
            }
        table.write_text(json.dumps(data), "utf-8")

        def learn(budget):
            shutil.rmtree(package, ignore_errors=True)
            options = () if exact else ("--selection", "static")
            self._run(
                *("learn", "--examples", table, "--architecture", architecture),
                *("--max-error", budget, *options, "--as", ITEM, "--out", package),
            )

        if exact:
            # This learner stops at the first formula inside the budget, so a wide
            # budget gives a poor one. Ask for zero, then allow what it reached.
            budget = 0
            for _ in range(4):
                try:
                    learn(budget)
                    break
                except LearnError as error:
                    reached = re.search(r"rerun with --max-error (\d+)", str(error))
                    if not reached or int(reached[1]) <= budget:
                        raise
                    budget = int(reached[1])
            else:
                raise LearnError("no stable error budget")
        else:
            learn(_WIDE)
        report = json.loads((package / "learn.json").read_text("utf-8"))
        if exact:
            # The holdout is null when every row was needed for training.
            measured, holdout = report["empirical"]["training"], report["empirical"]["holdout"]
        else:
            # Here `validation` covers all rows. The rows set aside belong to the trial.
            measured, model = report["validation"], report["model"]
            holdout = model["trials"][model["selected_trial"]].get("validation_before_refit")
        held_out = int(holdout["max_error"]) if holdout else None
        worst = int(measured["max_error"])
        if exact and holdout:
            worst = max(worst, held_out)
        return Fit(architecture, package, worst, held_out)

    def predict(self, fit, points):
        """Costs from the checked function itself, not from a Python copy."""
        inputs = self.work / f"{fit.architecture}-inputs.json"
        inputs.write_text(json.dumps([[int(v) for v in p] for p in points]), "utf-8")
        report = self._run(
            *("--package", fit.package, "learn", "--evaluate", "--item", ITEM, "--inputs", inputs)
        )
        if not report or len(report["rows"]) != len(points):
            raise LearnError("evaluation returned an unexpected number of rows")
        return [int(row["output"][0]) for row in report["rows"]]

    def minimize(self, fit, box):
        """Lowest predicted cost found in a box. The search is a heuristic."""
        bounds = json.dumps([[int(a), int(b)] for a, b in zip(box.low, box.high, strict=True)])
        report = self._run(
            *("--package", fit.package, "learn", "--item", ITEM, "--minimize"),
            *("--probes", self.probes, "--bounds", bounds),
        )
        if not report:
            raise LearnError("minimization returned no report")
        point = tuple(int(v) for v in report["best"]["input"])
        if any(not a <= v <= b for a, v, b in zip(box.low, point, box.high, strict=True)):
            raise LearnError("minimization left the requested bounds")
        return point, int(report["best"]["value"])
