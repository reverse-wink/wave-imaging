import numpy as np
from wave_imaging.forward.tissue import solve_lippmann_schwinger, tissue_far_field
from wave_imaging.grid import make_grid
from experiments.benchmarks.penetrable_circle_exact import exact_penetrable_circle_far_field


def test_ls_matches_exact_penetrable_circle_far_field() -> None:
    k = 3.0
    radius = 0.5
    contrast_val = 0.2
    obs_angles = np.linspace(0.0, 2.0 * np.pi, 32, endpoint=False)

    grid = make_grid(limit=1.0, n_points=41)
    contrast = np.zeros_like(grid.X, dtype=np.float64)
    contrast[grid.R <= radius] = contrast_val

    res = solve_lippmann_schwinger(grid, contrast, k=k, angle_deg=0.0)
    f_ls = tissue_far_field(res, obs_angles)
    f_exact = exact_penetrable_circle_far_field(obs_angles, k=k, radius=radius, contrast=contrast_val)

    rel_err = float(np.linalg.norm(f_ls - f_exact) / np.linalg.norm(f_exact))
    assert rel_err < 0.08
