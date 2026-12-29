"""Incremental replay must give the same files as a full independent rate pass."""

import math
from pathlib import Path

import pytest

from cf import refined_replay as rr


@pytest.fixture
def surfaces(tmp_path, monkeypatch):
    scattering = tmp_path / "nuclear/scattering"
    scattering.mkdir(parents=True)
    cases = ("a", rr.LARGEST)
    for case in cases:
        (scattering / f"{case}.npz").write_bytes(case.encode())
    (scattering / "convergence.csv").write_text(f"case,qp_mev,qn_mev\na,4,3\n{rr.LARGEST},4,3\n")
    monkeypatch.setattr(rr.refined_nuclear, "schedule", lambda: (dict.fromkeys(cases),))
    items = [
        ("A0", m, "base", dict(material="A", strain=0.0, mesh=m, pair=[4, 5], inner={"v": 1}))
        for m in (2, 4)
    ]
    checked, rates, bounds = [], [], []

    def validated(root, *, verify):
        checked.append(verify)
        return items

    def batch(job):
        models, records, _ = job
        tables = ([], [])
        for record in records:
            rates.append(record["mesh"])
            rate = (record["mesh"] + record["inner"]["v"]) * 1e-100
            parts = [rate / 6] * 6 + [rate / 2, rate / 2, rate]
            logs = dict(zip(rr.LOGS, map(math.log10, parts), strict=True))
            for model in models:
                base = dict(**rr.inner._identity(record), case=model.stem, steps=40, **logs)
                for temp, phase in rr._expected("driven"):
                    tables[0].append(
                        dict(
                            **base,
                            temperature_k=temp,
                            phase_deg=phase,
                            duration_fs=1000.0,
                            positive_work_ev=0.01,
                            log10_gain=math.log10(rate * 3.5e-4),
                        )
                    )
                for (temp,) in rr._expected("thermal"):
                    tables[1].append(dict(**base, temperature_k=temp))
        return tables

    def bound(job):
        record, _, _, pulses = job
        bounds.append(record["mesh"])
        return [
            dict(**p, log10_probability_bound=-60, log10_window_bound=-50, max_release_ev=4e6)
            for p in pulses
        ]

    monkeypatch.setattr(rr, "surfaces", validated)
    monkeypatch.setattr(rr.channel_stability, "_batch", batch)
    monkeypatch.setattr(rr.window_bound, "_calculate", bound)
    return items, checked, rates, bounds


def test_incremental_and_independent_tables_match(tmp_path, surfaces):
    items, checked, rates, bounds = surfaces
    cache = tmp_path / "cache"

    def tables():
        return {p.name: p.read_bytes() for p in tmp_path.glob("*.csv")}

    rr.replay(tmp_path, cache, incremental=True)
    assert rates == bounds == [2, 4]
    original = tables()
    rr.replay(tmp_path, cache, verify=True, incremental=True)
    assert rates == bounds == [2, 4]
    assert checked == [False, True]
    assert tables() == original

    # Invalidate only the first surface, so the first cached batch is now mesh 4.
    items[0][-1]["inner"]["v"] = 2
    rr.replay(tmp_path, cache, incremental=True)
    assert rates == bounds == [2, 4, 2]
    mixed = tables()
    assert mixed["driven.csv"] != original["driven.csv"]
    rr.replay(tmp_path, cache)
    assert rates == bounds == [2, 4, 2, 2, 4]
    assert tables() == mixed


def test_version_binds_every_model_code_and_settings(tmp_path, monkeypatch, surfaces):
    directory = tmp_path / "nuclear/scattering"
    models = sorted(directory.glob("*.npz"))
    source = tmp_path / "example.py"
    source.write_text("# first")
    monkeypatch.setattr(rr, "__file__", str(source))
    versions = [rr._rate_version(models)]
    for file in (*models, directory / "convergence.csv", source):
        file.write_bytes(file.read_bytes() + b"\n")
        versions.append(rr._rate_version(models))
    monkeypatch.setattr(rr.interior_report, "ALLOWANCE_EV", 4.6e6)
    versions.append(rr._rate_version(models))
    assert len(set(versions)) == len(versions)


def test_surface_key_is_order_independent_but_grid_specific(tmp_path, surfaces):
    (name, mesh, grid, record), _ = surfaces[0]

    def key(*item):
        return rr._rate_path(tmp_path, b"abc", item)

    initial = key(name, mesh, grid, record)
    assert initial == key(name, mesh, grid, dict(reversed(list(record.items()))))
    assert initial != key(name, mesh, "fine", record)
    assert initial != key(name, 6, grid, record)
    assert initial != key("B0", mesh, grid, record)


@pytest.mark.parametrize("damage", ["truncate", "substitute", "empty"])
def test_cache_corruption_fails_closed(tmp_path, surfaces, damage):
    _, _, rates, bounds = surfaces
    cache = tmp_path / "cache"
    rr.replay(tmp_path, cache, incremental=True)
    first, second = sorted((cache / "rates").glob("*.rates"))
    if damage == "truncate":
        first.write_bytes(first.read_bytes()[:-1])
    elif damage == "substitute":
        first.write_bytes(second.read_bytes())
    else:
        rr._save_rates(first, [[], [], []])
    with pytest.raises(ValueError, match="rate cache"):
        rr.replay(tmp_path, cache, incremental=True)
    assert rates == bounds == [2, 4]


def test_interrupted_replace_preserves_cache(tmp_path, monkeypatch):
    path = tmp_path / "input.rates"
    rr._save_rates(path, [1.0])
    original = path.read_bytes()

    def interrupt(self, target):
        assert target == path
        assert target.read_bytes() == original
        raise KeyboardInterrupt

    monkeypatch.setattr(Path, "replace", interrupt)
    with pytest.raises(KeyboardInterrupt):
        rr._save_rates(path, [2.0])
    assert path.read_bytes() == original
    assert list(tmp_path.iterdir()) == [path]
