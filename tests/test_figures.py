"""Regression checks for the persisted-data plot, independent of the eigensolver."""

import pytest

from cf import figures
from cf.study import save_csv, save_json


def test_plot_holds_structure_and_drive_fixed(tmp_path, monkeypatch):
    best = {
        "material": "TiD2",
        "strain": 0.0,
        "screening_a": 0.2,
        "temperature_k": 300.0,
        "coupling": 0.04,
        "phase_deg": 180.0,
        "log10_gain": -70.0,
        "interference_factor": 1.02,
        "log10_rate_boost": 1.0,
    }
    other = dict(
        best, phase_deg=0.0, interference_factor=0.99, log10_gain=-71.0, log10_rate_boost=0.0
    )
    rows = [
        best,
        other,
        dict(best, strain=0.02, log10_gain=-72.0),
        dict(best, screening_a=0.6, log10_gain=-120.0),
    ]
    save_csv(tmp_path / "driven.csv", rows)
    save_csv(tmp_path / "thermal.csv", [dict(best, log10_power_w_cm3=-102.0)])
    save_json(tmp_path / "summary.json", {"best_model_gain": best, "n_structures": 1})

    figures_written = []
    savefig = figures.Figure.savefig

    def capture(fig, *args, **kwargs):
        figures_written.append(fig)
        return savefig(fig, *args, **kwargs)

    monkeypatch.setattr(figures.Figure, "savefig", capture)
    path = figures.overview(tmp_path)
    assert path.name == "overview.png"
    assert path.read_bytes().startswith(b"\x89PNG")
    gain, thermal_ratio, difference = figures_written[0].axes
    assert [c.get_offsets()[0, 0] for c in gain.collections] == [-70.0, -120.0]
    assert [p.get_height() for p in thermal_ratio.patches] == pytest.approx([1.0, 10.0])
    assert [p.get_height() for p in difference.patches] == pytest.approx([-1.0, 2.0])
