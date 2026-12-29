"""Pin the sweep and common-radius curves to the published calculation."""

from pathlib import Path

import pytest

from cf import restricted_figure as figure

SOURCE = Path(__file__).resolve().parents[1] / "results/restricted/expanded/scattering"


def test_scalar_maxima_joint_counts_and_thresholds():
    errors, passed, points = figure._tables(SOURCE)
    assert errors[0] == pytest.approx(0.03539435831465429)
    assert errors[18] == pytest.approx(1.0640115331484942e-5)
    assert passed == {0: 57, 1: 50, 2: 52, 3: 37, 4: 12, 5: 0, 6: 0, 18: 0}
    # A single passing sector and cases with unequal joins do not qualify.
    assert set(points) == {
        (rank, s) for rank, start in enumerate((31, 31, 28, 29)) for s in range(start, 37)
    }
    assert points[2, 32] == pytest.approx(59.72317084869026 + 69.93917971440189)


def test_omitted_spin_check_rejected(monkeypatch):
    read = figure._read

    def partial(path):
        rows = read(path)
        return rows[:-1] if path.name == "screen.csv" else rows

    monkeypatch.setattr(figure, "_read", partial)
    with pytest.raises(ValueError, match="incomplete spin checks"):
        figure._tables(SOURCE)
