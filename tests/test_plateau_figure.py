"""Cross-check full scans against three-step summaries with a large early change."""

from io import BytesIO

import numpy as np
import pytest

from cf import plateau_figure as plot
from cf.study import save_csv


def _tables(root):
    folder = root / "expanded"
    folder.mkdir(parents=True, exist_ok=True)
    steps = []
    summary = []
    grids = {
        "join": range(40, 45),
        "deuteron": range(7, 11),
        "trimers": range(13, 17),
        "open": range(15, 19),
        "closed": range(6, 10),
        "compact": range(32, 129, 32),
        "combined": range(1, 5),
    }
    for i, (series, sizes) in enumerate(grids.items()):
        cases = [f"{series}_{s}" for s in sizes]
        for mode in ("driven", "thermal"):
            for k, material in enumerate(plot.NAMES):
                settings = (12 if k % 2 else 6) * (2 if mode == "driven" else 1)
                common = dict(mode=mode, series=series, material=material, settings=settings)
                changes = []
                for t, size in enumerate(sizes[1:]):
                    values = (
                        np.array([0.00021, 0.0034, 0.012, 0.046, 0.064, 0.202]) * (i + 1) / (t + 1)
                    )
                    if series == "join" and k == 3 and mode == "thermal":
                        values[1] = [1.21, 0.31, 0.45, 0.154][t]
                    if series == "open" and mode == "driven" and k == 8:
                        values[2] = 1.0
                    changes.append(values)
                    steps.append(
                        dict(
                            **common,
                            prior=cases[t],
                            prior_size=sizes[t],
                            case=cases[t + 1],
                            size=size,
                            **dict(zip(plot.FIELDS, values, strict=True)),
                        )
                    )
                summary.append(
                    dict(
                        **common,
                        first=cases[0],
                        final=cases[-1],
                        increases=len(changes),
                        tested=3,
                        **dict(zip(plot.FIELDS, np.max(changes[-3:], axis=0), strict=True)),
                    )
                )
    save_csv(folder / "channel_steps.csv", steps[::-1])
    save_csv(folder / "channel_stability.csv", summary[::-1])
    return root


def test_all_steps_include_early_radius_change(tmp_path):
    source = _tables(tmp_path)
    sizes, x = plot.maxima(source)
    assert sizes["join"] == [40, 41, 42, 43, 44]
    np.testing.assert_allclose(x["join"][:, 1], [1.21, 0.31, 0.45, 0.154])
    assert max(x["open"][:, 2]) == 1.0
    assert plot._percent(0.99999) == "<1%"
    assert plot._percent(1) == "1%"
    out = BytesIO()
    plot.render(source, out)
    assert out.getvalue().startswith(b"\x89PNG")


@pytest.mark.parametrize(
    "filename,field,value",
    [
        ("steps", "prior_size", 999),
        ("steps", "settings", 9),
        ("steps", plot.FIELDS[1], float("nan")),
        ("steps", "material", "unknown"),
        ("stability", plot.FIELDS[2], 8),
        ("stability", "tested", 2),
        ("stability", "material", "bad"),
    ],
)
def test_inconsistent_archive_rejected(tmp_path, filename, field, value):
    source = _tables(tmp_path)
    path = source / f"expanded/channel_{filename}.csv"
    rows = plot._read(path)
    rows[0][field] = value
    save_csv(path, rows)
    with pytest.raises(ValueError):
        plot.maxima(source)
