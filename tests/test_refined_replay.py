import math

import pytest

from cf import refined_replay as rr


def rows(mode, *, meshes=(2, 4, 6, 8), levels=rr.GRIDS, signal=None):
    for m in meshes:
        for i, q in enumerate(levels):
            for c in ("a", "b"):
                for protocol in rr._expected(mode):
                    row = dict(
                        material="A",
                        path="A0",
                        mesh=m,
                        quadrature=q,
                        case=c,
                        temperature_k=protocol[0],
                        steps=40 + m,
                    )
                    if mode == "driven":
                        row.update(phase_deg=protocol[1])
                    for key in rr.LOGS:
                        rate = 1e-120 if protocol[-1] == 0 else 1e-97
                        if signal and key == "log10_j0_n_s":
                            rate *= signal(m, i, c)
                        row[key] = math.log10(rate)
                    yield row


@pytest.mark.parametrize("mode", rr.MODES)
def test_only_one_branch_fails_at_finest_mesh(mode):
    data = list(rows(mode, signal=lambda m, i, c: 1.03 if m == 8 and i == 3 and c == "b" else 1))
    tests, changes, spans = rr.compare(mode, data, ["a", "b"])
    assert len(tests) == 2 and len(changes) == 6 and len(spans) == 2
    for row in tests:
        assert row["j0_n_recent_pct"] == pytest.approx(3)
        assert row["total_recent_pct"] == 0
        assert row["status"] == "unstable"
    for row in spans:
        assert row["max_j0_n_span_pct"] == pytest.approx(3)
        assert row["max_rate_span_pct"] == 0
    assert sum(not r["passed"] for r in changes) == 2


def test_tail_and_threshold():
    data = rows(
        "thermal", meshes=(2, 4, 6, 8, 10), signal=lambda m, i, c: (2 if m == 2 else 1) * 1.01**i
    )
    (outer, inner), _, _ = rr.compare("thermal", data, ["a", "b"])
    assert outer["status"] == "stable" and outer["increases"] == 4
    assert inner["status"] == "unstable"


def test_crystal_requires_all_paths_and_both_axes():
    summary = []
    for mode in rr.MODES:
        data = list(rows(mode))
        output = rr.compare(mode, data, ["a", "b"])[0]
        summary.extend(output)
    assert rr.coverage({"A": {"A0"}}, summary)[0]["both_stable"]
    with pytest.raises(ValueError, match="coverage"):
        rr.coverage({"A": {"A0", "A1"}}, summary)
    for mode in rr.MODES:
        data = list(rows(mode, meshes=(2, 4)))
        for row in data:
            row["path"] = "A1"
        summary.extend(rr.compare(mode, data, ["a", "b"])[0])
    result = rr.coverage({"A": {"A0", "A1"}}, summary)[0]
    assert result["inner_status"] == "stable"
    assert result["outer_status"] == "insufficient"
    assert result["outer_stable_paths"] == 1
    assert not result["both_stable"]


@pytest.mark.parametrize("error", ["duplicate", "missing", "nan", "mesh", "inner"])
def test_bad_table(error):
    data = list(rows("thermal"))
    if error == "duplicate":
        data.append(data[0])
    elif error == "missing":
        data.pop()
    elif error == "nan":
        data[0][rr.LOGS[0]] = math.nan
    elif error == "mesh":
        data = [r for r in data if r["mesh"] != 4]
    elif error == "inner":
        data = [r for r in data if r["quadrature"] != "fine"]
    with pytest.raises(ValueError):
        rr.compare("thermal", data, ["a", "b"])


def test_common_leader_does_not_mix_different_grids():
    data = []
    for name, mesh, total in (("A0", 2, 1e-90), ("A1", 2, 2e-90), ("A0", 4, 3e-90)):
        r = dict(
            material="A",
            path=name,
            mesh=mesh,
            quadrature="base",
            phase_deg=0.0,
            duration_fs=1.0,
            positive_work_ev=1.0,
            case=rr.LARGEST,
            log10_gain=math.log10(3.5e-9 * total),
        )
        for k, part in zip(rr.LOGS, [1 / 6] * 6 + [0.5, 0.5, 1.0], strict=True):
            r[k] = math.log10(total * part)
        data.append(r)
    common, latest = rr._leaders(data, (4, 3))
    assert (common["path"], latest["path"]) == ("A1", "A0")
    data[-1]["log10_gain"] = -50.0
    with pytest.raises(ArithmeticError):
        list(rr._leaders(data, (4, 3)))


def test_next_mesh_requires_one_pass_per_mode_and_stops_at_budget():
    from cf.refined_scan import next_level

    rows = [
        dict(path="A", axis="outer", current=8, status="stable"),
        dict(path="B", axis="outer", current=6, status="unstable"),
        dict(path="B", axis="outer", current=6, status="stable"),
        dict(path="C", axis="inner", current="fine", status="insufficient"),
        dict(path="D", axis="outer", current=8, status="unstable"),
        dict(path="D", axis="outer", current=8, status="unstable"),
    ]
    assert next_level(rows, 10) == (8, ["B"])
    assert next_level(rows, 6) is None
    rows[1]["status"] = "stable"
    assert next_level(rows, 10) == (10, ["D"])


def test_historical_span_keeps_all_original_cases():
    from cf import plateau_study, refined_compare, refined_nuclear

    source = next(rows("driven"))
    source.update(strain=0.0, bond="4-5", variant="direct", levels=40, dx_a=0.003)
    old = plateau_study.schedule()[0].keys()
    new = refined_nuclear.schedule()[0].keys()
    history = [dict(source, case=c) for c in old]
    current = [dict(source, case=c) for c in new]
    for r in history:
        if r["case"] not in new:
            r["log10_j0_n_s"] += math.log10(1.02)
    data = refined_compare.compare("driven", history, current)
    spans = {r["scan"]: r["span_pct"] for r in data if r["channel"] == "j0_n"}
    assert spans == pytest.approx(dict(previous=2.0, refined=0.0, union=2.0))
    next(r for r in current if r["case"] == "primary")["log10_rate_s"] += 0.1
    with pytest.raises(ArithmeticError, match="retained"):
        refined_compare.compare("driven", history, current)


def test_collect_skips_logs_and_cold_bootstrap(tmp_path, monkeypatch):
    from cf import approach

    task = next(t for t in approach.paths() if t[1].name == "PdD")
    monkeypatch.setattr(approach, "paths", lambda: [task])
    (tmp_path / "k2.log").write_text("JOB DONE.")
    for k in (2, 4):
        for i, _ in rr.refined_pw.direct(task):
            path = tmp_path / f"k{k}" / task[0] / f"{i:02d}"
            path.mkdir(parents=True)
            (path / "pw.log").write_text("JOB DONE.")
    rr.collect(tmp_path, tmp_path / "archive")
    assert not (tmp_path / "archive").exists()


def test_pathwise_scan_rechecks_before_claiming_convergence(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from cf import refined_scan as scan

    (tmp_path / "nuclear/scattering").mkdir(parents=True)
    (tmp_path / "nuclear/scattering" / (rr.LARGEST + ".npz")).touch()
    args = SimpleNamespace(
        root=tmp_path,
        cache=tmp_path,
        work=tmp_path,
        jobs=1,
        verify=True,
        pathwise=True,
        memory_gib=8,
        disk_gib=1,
        max_mesh=12,
        cold=False,
        pw="pw",
        pseudo="pseudo",
        nls=None,
        nlf=None,
    )
    monkeypatch.setattr(scan, "_ready_inner", lambda *a: True)
    monkeypatch.setattr(scan, "_ready", lambda a: True)
    monkeypatch.setattr(scan.approach, "paths", lambda: [("A", SimpleNamespace(name="TiD2"))])
    monkeypatch.setattr(scan, "_path_order", lambda work, names, mesh: names)
    monkeypatch.setattr(scan.refined_queue, "plan", lambda work, names, mesh: (names, mesh))
    events = []

    def run(plan, **kwargs):
        assert kwargs["one_path"] and kwargs["jobs"] == 1
        events.append(plan)
        return 1

    monkeypatch.setattr(scan.refined_queue, "run", run)
    monkeypatch.setattr(rr, "collect", lambda *a, **kw: None)

    def replay(root, cache, n, verify, incremental=False):
        assert n == 1 and verify
        events.append("incremental" if incremental else "independent")
        return {
            "coverage": [
                dict(
                    material="TiD2", both_stable=True, inner_status="stable", outer_status="stable"
                )
            ]
        }

    monkeypatch.setattr(rr, "replay", replay)
    monkeypatch.setattr(scan.refined_compare, "report", lambda root: None)
    monkeypatch.setattr(rr, "_read", lambda path: [dict(selection="latest", gain=1e-100)])
    assert scan.run(args)
    assert events == [(["A"], 4), "incremental", "independent"]
    assert (tmp_path / "scan.json").is_file()
