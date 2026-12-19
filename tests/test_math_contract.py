from pathlib import Path
import numpy as np
from wave_imaging.grid import make_grid
from wave_imaging.waves import plane_wave, point_source, snapshot, wavenumber


def test_math_contract_doc_exists() -> None:
    contract = Path("docs/math_contract_2d.md")
    assert contract.exists()
    text = contract.read_text(encoding="utf-8")
    assert "exp(-i\\omega t)" in text
    assert "(c_0 / c(\\mathbf{x}))^2 - 1" in text


def test_time_harmonic_convention_matches_snapshot() -> None:
    grid = make_grid(limit=1.0, n_points=21)
    k = wavenumber(1e6, 1540.0)
    u_plane = plane_wave(grid, k=k, angle_deg=30.0)
    assert np.allclose(snapshot(u_plane, phase=0.0), np.real(u_plane))
    assert np.allclose(snapshot(u_plane, phase=np.pi / 2.0), np.imag(u_plane))
    assert np.all(np.isfinite(point_source(grid, k=k, source_xy=(0.0, 0.0), eps=1e-3)))
