"""Check shifts, phases and energy accounting with independent limits."""

import math
from pathlib import Path

import numpy as np
import pytest

from cf import coupled, surface_transport
from cf import precise_replay as audit

ROOT = Path(__file__).resolve().parents[1] / "results/integrals/expanded"


def test_interference_retains_sub_binary64_signal():
    mp = surface_transport._context(50)
    # ρ=vv† for v=(1,i), so the complex amplitude is a[0]+i*a[1].
    v = np.array([1, 1j])
    d = np.outer(v, v.conj())
    epsilon = mp.mpf("1e-24")
    a = [[mp.one, mp.j * (1 - epsilon)], [mp.one, -mp.j]]
    counts, diagonal, residual = audit._contraction(mp, a, d)
    assert abs(counts[0] / epsilon**2 - 1) < mp.mpf("1e-35")
    assert counts[1] == 4
    assert diagonal == [1 + (1 - epsilon) ** 2, 2]
    assert residual == 0
    with pytest.raises(ValueError):
        audit._contraction(mp, a, d[:, :1])
    with pytest.raises(ArithmeticError):
        audit._contraction(mp, a, -d)


def test_gibbs_and_branch_sums():
    mp = surface_transport._context(50)
    strengths = [1, 4, 9, 16, 25, 36]
    amplitudes = [[mp.mpf(i), mp.j * i] for i in range(1, 7)]
    for temperature in (100.0, 300.0):
        rates = audit._thermal(mp, amplitudes, [mp.zero, mp.mpf("0.1")], temperature)
        assert max(abs(x - y) for x, y in zip(rates, strengths, strict=True)) < mp.mpf("1e-60")
    with pytest.raises(ValueError):
        audit._thermal(mp, amplitudes, [mp.zero, mp.one], 0.0)
    # P branches sum to 35 and n branches sum to 56. Use artificial releases
    # 4 and 3 with positive work of 2 so that both spin gains are simple.
    ref = {
        "log10_" + name: math.log10(x) for name, x in zip(audit.CHANNELS, strengths, strict=True)
    }
    ref.update(
        {
            "log10_events": math.log10(91),
            "log10_p": math.log10(35),
            "log10_n": math.log10(56),
            "log10_output_ev": math.log10(308),
            "log10_gain": math.log10(154),
            "log10_j0_gain": math.log10(8),
            "log10_j2_gain": math.log10(146),
        }
    )
    row = audit._account(mp, rates, (mp.mpf(4), mp.mpf(3)), ref, work=mp.mpf(2))
    assert float(row["gain"]) == 154
    assert all(v < 1e-14 for k, v in row.items() if k.endswith("_relative"))
    with pytest.raises(ValueError):
        audit._account(mp, rates, (mp.mpf(4), mp.mpf(3)), ref, work=mp.zero)


@pytest.mark.parametrize("sector", [0, 2])
def test_local_response_at_new_energy(sector):
    mp = surface_transport._context(50)
    bd = coupled.load(ROOT / "scattering/primary.npz")[sector // 2]
    model = audit.Readout(mp, bd)
    energy = mp.mpf("47.218349")
    actual = model(energy)
    ref = audit._direct(mp, bd, energy)
    assert max(abs(a / b - 1) for a, b in zip(actual, ref, strict=True)) < mp.mpf("1e-49")
    assert model(model.nodes[3]) == model.values[3]
    with pytest.raises(ValueError):
        model(mp.mpf("100.0001"))


def test_duplicate_levels_rejected(tmp_path):
    path = tmp_path / "levels.csv"
    header = ",".join(audit.KEY) + ",level\n"
    row = "TiD2,0.0,1-2,4,direct,40,0.003,40,2\n"
    path.write_text(header + row + row, encoding="utf8")
    with pytest.raises(ValueError, match="duplicate"):
        audit._group(tmp_path, path.name, "level")
