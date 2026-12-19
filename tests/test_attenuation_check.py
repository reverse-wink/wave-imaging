import numpy as np
from wave_imaging.forward.tissue import scattered_at_points, solve_lippmann_schwinger
from wave_imaging.grid import make_grid, sensor_ring


def test_complex_wavenumber_attenuation_is_finite_and_distinct() -> None:
    grid = make_grid(limit=1.0, n_points=21)
    obs_x, obs_y, _ = sensor_ring(radius=3.0, n_sensors=12)
    contrast = np.zeros_like(grid.X, dtype=np.float64)
    contrast[grid.R <= 0.45] = 0.20

    u0 = scattered_at_points(solve_lippmann_schwinger(grid, contrast, k=2.5 + 0.0j, angle_deg=0.0), obs_x, obs_y)
    ua = scattered_at_points(solve_lippmann_schwinger(grid, contrast, k=2.5 + 0.15j, angle_deg=0.0), obs_x, obs_y)

    assert np.all(np.isfinite(u0)) and np.all(np.isfinite(ua))
    assert float(np.linalg.norm(ua - u0) / np.linalg.norm(u0)) > 0.05
