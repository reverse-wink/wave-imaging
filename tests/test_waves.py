import numpy as np
from wave_imaging.grid import make_grid
from wave_imaging.waves import plane_wave, point_source, wavelength, wavenumber


def _discrete_laplacian(u: np.ndarray, h: float) -> np.ndarray:
    """5-point finite-difference Laplacian on interior grid points."""
    return (
        u[2:, 1:-1] + u[:-2, 1:-1] + u[1:-1, 2:] + u[1:-1, :-2] - 4.0 * u[1:-1, 1:-1]
    ) / (h**2)


def test_ultrasound_wavelength_conversion() -> None:
    k = wavenumber(frequency_hz=1.54e6, sound_speed=1540.0)
    assert np.isclose(wavelength(k), 1e-3, rtol=1e-12)


def test_plane_wave_unit_amplitude() -> None:
    grid = make_grid(limit=2.0, n_points=101)
    u = plane_wave(grid, k=5.0, angle_deg=37.0)
    assert np.allclose(np.abs(u), 1.0, atol=1e-14)


def test_plane_wave_obeys_helmholtz_second_order() -> None:
    k = 3.0
    g_coarse = make_grid(limit=2.0, n_points=101)
    g_fine = make_grid(limit=2.0, n_points=201)

    u_c = plane_wave(g_coarse, k=k, angle_deg=25.0)
    u_f = plane_wave(g_fine, k=k, angle_deg=25.0)

    res_c = np.max(np.abs(_discrete_laplacian(u_c, g_coarse.h) + k**2 * u_c[1:-1, 1:-1]))
    res_f = np.max(np.abs(_discrete_laplacian(u_f, g_fine.h) + k**2 * u_f[1:-1, 1:-1]))

    ratio = res_c / res_f
    assert 3.8 < ratio < 4.2, f"Expected ~4x O(h^2) convergence, got {ratio:.3f}"


def test_point_source_2d_energy_decay() -> None:
    k = 10.0
    grid = make_grid(limit=4.0, n_points=401)
    u = point_source(grid, k=k, source_xy=(0.0, 0.0))

    center = 200
    val_r2 = np.sqrt(grid.X[center, center + 100]) * np.abs(u[center, center + 100])
    val_r4 = np.sqrt(grid.X[center, center + 200]) * np.abs(u[center, center + 200])
    assert np.isclose(val_r2, val_r4, rtol=1e-2)
