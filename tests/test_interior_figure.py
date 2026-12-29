"""Check final-window selection independently of nuclear case and CSV order."""

from io import BytesIO

import pytest

from cf import interior_figure as figure
from cf.study import save_csv


@pytest.fixture
def tables(tmp_path):
    driven, thermal = [], []
    for name, size, worst in (
        ("join_17", 29, 2.5),
        ("join_small", 30, 3.5),
        ("open", 16, 0.5),
        ("join", 29, 1.5),
        ("join_17_small", 30, 4.5),
    ):
        driven.append(
            dict(
                model="expanded",
                series=name,
                final="shared",
                size=size,
                settings=180,
                increases=4,
                tested=3,
                max_events_change_pct=0.12,
                max_change_pct=0.87,
            )
        )
        for i, material in enumerate(figure.NAMES):
            row = dict(
                series=name,
                case="shared",
                material=material,
                size=size,
                tested=3,
                settings=12 if i < 5 else 6,
                max_change_pct=0.03,
                window_max_change_pct=worst if i == 2 else 0.08,
            )
            # An earlier window, out of order, has a much larger maximum.
            thermal.extend([row, dict(row, case="prior", size=size - 1, window_max_change_pct=99)])
    (tmp_path / "expanded").mkdir()
    save_csv(tmp_path / "stability.csv", driven)
    save_csv(tmp_path / "expanded/thermal_steps.csv", thermal)
    return tmp_path


def test_all_series_use_their_own_final_window(tables):
    scans = figure.maxima(tables)
    assert [s.series for s in scans] == ["open", "join", "join_17", "join_small", "join_17_small"]
    assert [s.changes for s in scans] == [(0.12, 0.87, x) for x in (0.5, 1.5, 2.5, 3.5, 4.5)]
    assert [s.label for s in scans[1:]] == [
        f"Radius · {widths} open widths, {size} basis"
        for size in ("large", "small")
        for widths in (16, 17)
    ]
    png = BytesIO()
    figure.render(tables, png)
    assert png.getvalue().startswith(b"\x89PNG")


@pytest.mark.parametrize(
    "bad", [{"material": "unrecognized"}, {"tested": 2}, {"window_max_change_pct": "nan"}]
)
def test_bad_final_material_cannot_be_hidden_by_a_larger_maximum(tables, bad):
    path = tables / "expanded/thermal_steps.csv"
    rows = figure._read(path)
    rows[0].update(bad)
    save_csv(path, rows)
    with pytest.raises(ValueError, match="join_17"):
        figure.maxima(tables)


def test_missing_driven_series_is_rejected(tables):
    path = tables / "stability.csv"
    save_csv(path, figure._read(path)[1:])
    with pytest.raises(ValueError, match="scans differ"):
        figure.maxima(tables)
