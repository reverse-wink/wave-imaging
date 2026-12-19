import numpy as np
from wave_imaging.forward.tissue import solve_lippmann_schwinger, tissue_far_field
from wave_imaging.grid import make_grid


def test_tissue_ls_reciprocity_and_finiteness() -> None:
    grid = make_grid(limit=1.0, n_points=25)
    contrast = np.zeros_like(grid.X, dtype=np.float64)
    contrast[grid.R <= 0.45] = 0.2

    angles = np.linspace(0.0, 2.0 * np.pi, 6, endpoint=False)
    U = np.zeros((6, 6), dtype=np.complex128)
    for j, ang in enumerate(angles):
        res = solve_lippmann_schwinger(grid, contrast, k=2.5, angle_deg=float(np.rad2deg(ang)))
        U[:, j] = tissue_far_field(res, angles)

    assert np.all(np.isfinite(U))
    rel_asym = float(np.linalg.norm(U - U.T) / max(np.linalg.norm(U), 1e-15))
    assert rel_asym < 0.15
