import numpy as np
from wave_imaging.forward.tissue import make_tissue_phantom
from wave_imaging.grid import make_grid
from wave_imaging.inverse.regularization import add_relative_noise
from wave_imaging.inverse.sampling import (
    circle_far_field_matrix,
    linear_sampling_map,
    tissue_far_field_matrix,
)


def test_shifted_circle_far_field_matrix_obeys_reciprocity() -> None:
    """Shifted obstacle must still satisfy u_inf(x_hat; d) = u_inf(-d; -x_hat)."""
    n_angles = 32
    half = n_angles // 2
    U, _ = circle_far_field_matrix(
        k=6.0, radius=0.75, center=(0.45, -0.30), n_angles=n_angles, bc="soft"
    )
    U_recip = np.roll(np.roll(U.T, half, axis=0), half, axis=1)
    assert np.allclose(U, U_recip, atol=1e-12)


def test_lsm_locates_shifted_sound_soft_obstacle() -> None:
    """Linear Sampling Method recovers an off-center circle from 2% noisy far-field data."""
    k, radius = 6.0, 0.75
    cx, cy = 0.40, -0.30
    U, angles = circle_far_field_matrix(
        k=k, radius=radius, center=(cx, cy), n_angles=48, bc="soft"
    )
    noisy_U = add_relative_noise(U, noise_level=0.02, seed=42)

    grid = make_grid(limit=2.0, n_points=81)
    indicator = linear_sampling_map(grid, noisy_U, angles, k=k)

    dist = np.hypot(grid.X - cx, grid.Y - cy)
    peak_idx = np.unravel_index(np.argmax(indicator), indicator.shape)
    assert dist[peak_idx] < radius
    assert float(np.mean(indicator[dist <= 0.65])) > 2.5 * float(np.mean(indicator[dist >= 1.15]))


def test_lsm_locates_penetrable_biological_phantom_without_material_info() -> None:
    """LSM identifies the support of the asymmetric tissue phantom from noisy far-field echoes."""
    k = 5.0
    data_grid = make_grid(limit=1.2, n_points=29)
    contrast = make_tissue_phantom(data_grid)
    U, angles = tissue_far_field_matrix(data_grid, contrast, k=k, n_angles=32)
    noisy_U = add_relative_noise(U, noise_level=0.02, seed=7)

    vis_grid = make_grid(limit=2.0, n_points=71)
    indicator = linear_sampling_map(vis_grid, noisy_U, angles, k=k)

    organ = ((vis_grid.X / 0.95) ** 2 + (vis_grid.Y / 0.72) ** 2) <= 1.0
    far_out = vis_grid.R >= 1.4
    peak_idx = np.unravel_index(np.argmax(indicator), indicator.shape)

    assert organ[peak_idx]
    assert float(np.mean(indicator[organ])) > 1.8 * float(np.mean(indicator[far_out]))