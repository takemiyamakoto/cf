"""Check the all-pole response, finite spinor spaces and the published numerical scan."""

import csv
from pathlib import Path

import numpy as np
import pytest

from cf import coupled
from cf import four_body as fb
from cf import spinor_study as study

ROOT = Path(__file__).resolve().parents[1] / "results/resolved/spinors/scattering"


def rows(name):
    with (ROOT / name).open() as f:
        return list(csv.DictReader(f))


@pytest.mark.parametrize("j", [0, 2])
def test_resolve_without_metric_truncation(j, tmp_path):
    rng = np.random.default_rng(838 + j)
    k = 22
    e = np.array([-2.0, -8.0, -7.0])
    x = rng.normal(size=(k, k))
    h = x + x.T
    u = np.linalg.qr(rng.normal(size=(k, k)))[0]
    g = u @ np.diag(np.geomspace(1.0e-8, 1.0, k)) @ u.T
    m = rng.normal(size=(3 + j, k))
    block = h, g, np.zeros_like(h), m, 5
    z, d = study.resolve(j, block, e)
    assert len(z.poles) == k
    assert 0 < d["norm_rcond"] < 1.0e-8
    assert study.direct_check(z, block)["relative_derivative_error"] < 1.0e-6
    for energy in (1.0e-5, 7.0e-5):
        expected = np.linalg.inv(m @ np.linalg.solve(h - energy * g, m.T))
        np.testing.assert_allclose(z.derivative(energy), expected, atol=2.0e-7, rtol=2.0e-7)
    with pytest.raises(np.linalg.LinAlgError):
        study.resolve(j, (h, -g, h, m, 5), e)


def test_sequence_intersections_and_radial_nesting():
    configs = study.configurations()
    groups = {}
    for r in study.sequence(configs):
        groups.setdefault(r["series"], []).append(r["case"])
    assert set.intersection(*[set(seq) for seq in groups.values()]) == {"n0192"}
    assert set.union(*[set(seq) for seq in groups.values()]) == set(configs)
    widths = study.radial_widths(21)
    prior = set()
    for name in groups["relative"]:
        n = configs[name][3]
        keep = set(widths[study.restrict(n)])
        assert len(keep) == n and prior < keep
        prior = keep


def test_archive_all_directions_kept():
    configs = study.configurations()
    table = rows("convergence.csv")
    assert [r["case"] for r in table] == list(configs)
    assert [
        dict(series=r["series"], case=r["case"], size=int(r["size"])) for r in rows("sequence.csv")
    ] == list(study.sequence(configs))
    for r in table:
        name = r["case"]
        nd, nt, nc, nr, num = configs[name]
        assert [int(r[k]) for k in ("nd", "nt", "compact", "nr", "degree")] == [nd, nt, nc, nr, num]
        zero, two = coupled.load(ROOT / f"{name}.npz")
        assert zero.channels.tolist() == [0, 1, 2]
        assert two.channels.tolist() == [0, 1, 2, 1, 2]
        factors = np.zeros(2)
        for state in (zero, two):
            j = state.J
            assert state.spinor and not state.fixed
            assert len(state.poles) == (j + 2) * nc + (j + 3) * num
            assert float(r[f"j{j}_surface_residual"]) < 1e-6
            assert float(r[f"j{j}_norm_rcond"]) > 0
            factors += (1 + 2 * j) * fb.threshold(state)[1].reshape(-1, 2).sum(axis=0)
        np.testing.assert_allclose(
            factors, [float(r["sp_kev_b"]), float(r["sn_kev_b"])], rtol=1.0e-10
        )
        assert 2 * float(r["deuteron_mev"]) - zero.poles[0] == pytest.approx(float(r["alpha_mev"]))
    direct = rows("direct.csv")
    assert [int(r["J"]) for r in direct] == [0, 2]
    assert max(float(r["relative_derivative_error"]) for r in direct) < 1.0e-6
