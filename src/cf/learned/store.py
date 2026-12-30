"""Keep every score on disk as soon as it is finished, and never repeat one."""

from __future__ import annotations

import csv
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, fields
from pathlib import Path

from threadpoolctl import threadpool_limits

from .score import Score, score, version
from .space import NAMES, decode, encode

_CASTS = {"str": str, "int | None": int, "float | None": float}
FIELDS = {f.name: _CASTS[f.type] for f in fields(Score)}
COLUMNS = ("version", *NAMES, *FIELDS)


def read_rows(path):
    """Rows of a CSV that may end in the middle of a line after an interruption."""
    path = Path(path)
    if not path.exists():
        return []
    text = path.read_text("utf-8")
    whole = text[: text.rfind("\n") + 1]
    if whole != text:
        path.write_text(whole, "utf-8")
    return list(csv.DictReader(whole.splitlines()))


def append_rows(path, columns, rows):
    path = Path(path)
    new = not path.exists() or not path.stat().st_size
    if not new:
        with path.open(encoding="utf-8", newline="") as stream:
            if next(csv.reader(stream)) != list(columns):
                raise ValueError(f"{path} has different columns. Use a new directory")
    with path.open("a", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, columns, lineterminator="\n")
        if new:
            writer.writeheader()
        writer.writerows(rows)


def parse_score(row):
    return Score(**{k: cast(row[k]) if row[k] != "" else None for k, cast in FIELDS.items()})


def _limited(function, point):
    with threadpool_limits(1):
        return function(point)


class Store:
    """Scores by grid point. Other files are read but never written."""

    def __init__(self, path, *, others=(), jobs=1, function=score, progress=None):
        self.path, self.jobs, self.function = Path(path), jobs, function
        self.progress, self.pool = progress, None
        self.scores = {}
        for file in (*others, self.path):
            for row in read_rows(file):
                if row["version"] == version():
                    self.scores[encode(row)] = parse_score(row)

    def __enter__(self):
        return self

    def __exit__(self, *_):
        if self.pool:
            self.pool.shutdown(cancel_futures=True)
            self.pool = None

    def __call__(self, points):
        points = [tuple(map(int, p)) for p in points]
        missing = [p for p in dict.fromkeys(points) if p not in self.scores]
        if self.jobs > 1 and len(missing) > 1:
            self.pool = self.pool or ProcessPoolExecutor(self.jobs)
            futures = {self.pool.submit(_limited, self.function, p): p for p in missing}
            for future in as_completed(futures):
                self._save(futures[future], future.result())
        else:
            for p in missing:
                self._save(p, _limited(self.function, p))
        return [self.scores[p] for p in points]

    def _save(self, point, result):
        self.scores[point] = result
        append_rows(self.path, COLUMNS, [{"version": version()} | decode(point) | asdict(result)])
        if self.progress:
            self.progress(point, result)
