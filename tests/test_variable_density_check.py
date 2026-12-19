import numpy as np
from wave_imaging.forward.tissue import scattered_at_points, solve_lippmann_schwinger
from wave_imaging.grid import make_grid, sensor_ring


def test_contrast_perturbation_changes_scattered_field() -> None:
    grid = make_grid(limit=1.0, n_points=21)
    obs_x, obs_y, _ = sensor_ring(radius=3.0, n_sensors=12)

    m1 = np.zeros_like(grid.X, dtype=np.float64)
    m1[grid.R <= 0.45] = 0.20
    m2 = m1.copy()
    m2[grid.R <= 0.20] = 0.45

    u1 = scattered_at_points(solve_lippmann_schwinger(grid, m1, k=2.5, angle_deg=0.0), obs_x, obs_y)
    u2 = scattered_at_points(solve_lippmann_schwinger(grid, m2, k=2.5, angle_deg=0.0), obs_x, obs_y)

    assert np.all(np.isfinite(u1)) and np.all(np.isfinite(u2))
    assert float(np.linalg.norm(u2 - u1) / np.linalg.norm(u1)) > 0.05
