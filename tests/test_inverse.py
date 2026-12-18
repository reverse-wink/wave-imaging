import numpy as np
from wave_imaging.forward.tissue import make_tissue_phantom
from wave_imaging.grid import make_grid, sensor_ring
from wave_imaging.inverse.reconstruction import (
    build_scattering_operator,
    collect_multistatic_data,
    reconstruct_born,
    reconstruct_born_iterative,
)
from wave_imaging.inverse.regularization import (
    add_relative_noise,
    morozov_alpha,
    tikhonov_solve,
)


def test_tikhonov_matches_normal_equations() -> None:
    rng = np.random.default_rng(0)
    A = rng.standard_normal((25, 12)) + 1j * rng.standard_normal((25, 12))
    b = rng.standard_normal(25) + 1j * rng.standard_normal(25)
    alpha = 0.05

    x_svd = tikhonov_solve(A, b, alpha=alpha)
    x_ne = np.linalg.solve(A.conj().T @ A + alpha * np.eye(12), A.conj().T @ b)
    assert np.allclose(x_svd, x_ne, atol=1e-11)


def test_morozov_discrepancy_hits_target_residual() -> None:
    rng = np.random.default_rng(1)
    # Construct severely ill-posed matrix with exponentially decaying singular values
    U, _ = np.linalg.qr(rng.standard_normal((40, 20)))
    V, _ = np.linalg.qr(rng.standard_normal((20, 20)))
    s = np.geomspace(1.0, 1e-8, 20)
    A = (U * s) @ V.T

    x_true = np.linspace(1.0, -1.0, 20)
    b_clean = A @ x_true
    noise = rng.standard_normal(40)
    noise *= 0.02 * np.linalg.norm(b_clean) / np.linalg.norm(noise)
    b_noisy = b_clean + noise
    delta = float(np.linalg.norm(noise))

    alpha = morozov_alpha(A, b_noisy, noise_norm=delta, tau=1.05)
    x_reg = tikhonov_solve(A, b_noisy, alpha=alpha)
    x_unreg = tikhonov_solve(A, b_noisy, alpha=1e-16)

    assert np.isclose(np.linalg.norm(A @ x_reg - b_noisy), 1.05 * delta, rtol=1e-5)
    assert np.linalg.norm(x_reg - x_true) < 0.01 * np.linalg.norm(x_unreg - x_true)


def test_born_reconstruction_locates_weak_inclusion_without_inverse_crime() -> None:
    """Data generated on finer 33x33 exact grid; reconstructed on coarser 23x23 grid."""
    k = 4.0
    inc_angles = np.linspace(0.0, 360.0, 16, endpoint=False)
    sx, sy, _ = sensor_ring(radius=2.4, n_sensors=32)

    data_grid = make_grid(limit=1.2, n_points=33)
    cx, cy = 0.35, -0.25
    true_fine = np.where((data_grid.X - cx) ** 2 + (data_grid.Y - cy) ** 2 <= 0.35**2, 0.08, 0.0)
    data = collect_multistatic_data(data_grid, true_fine, k, inc_angles, sx, sy, mode="exact")
    noisy = add_relative_noise(data, noise_level=0.02, seed=7)

    inv_grid = make_grid(limit=1.2, n_points=23)
    m_rec = reconstruct_born(inv_grid, noisy, k, inc_angles, sx, sy, alpha=1e-2)

    peak_idx = np.unravel_index(np.argmax(m_rec), m_rec.shape)
    est_x, est_y = inv_grid.X[peak_idx], inv_grid.Y[peak_idx]
    assert np.hypot(est_x - cx, est_y - cy) < 0.25


def test_born_iterative_improves_strong_tissue_misfit_and_separates_structures() -> None:
    """BIM lowers nonlinear data misfit over 1-step Born and resolves tumor > organ > cyst."""
    k = 4.0
    inc_angles = np.linspace(0.0, 360.0, 16, endpoint=False)
    sx, sy, _ = sensor_ring(radius=2.4, n_sensors=32)

    data_grid = make_grid(limit=1.2, n_points=33)
    phantom_fine = make_tissue_phantom(data_grid)
    data = collect_multistatic_data(data_grid, phantom_fine, k, inc_angles, sx, sy, mode="exact")
    noisy = add_relative_noise(data, noise_level=0.02, seed=11)

    inv_grid = make_grid(limit=1.2, n_points=23)
    m_bim, misfits = reconstruct_born_iterative(
        inv_grid, noisy, k, inc_angles, sx, sy, alpha=2e-2, n_iters=4
    )

    assert misfits[-1] < misfits[0]

    tumor_mask = ((inv_grid.X - 0.30) ** 2 + (inv_grid.Y - 0.18) ** 2) <= 0.22**2
    cyst_mask = ((inv_grid.X + 0.38) ** 2 + (inv_grid.Y + 0.15) ** 2) <= 0.18**2
    assert float(np.mean(m_bim[tumor_mask])) > 0.30
    assert float(np.mean(m_bim[cyst_mask])) < 0.10


def test_born_operator_singular_values_decay_severely() -> None:
    """Confirm severe ill-posedness: condition number of Born operator is huge."""
    inv_grid = make_grid(limit=1.2, n_points=21)
    inc_angles = np.linspace(0.0, 360.0, 12, endpoint=False)
    sx, sy, _ = sensor_ring(radius=2.4, n_sensors=24)
    A = build_scattering_operator(inv_grid, k=4.0, inc_angles_deg=inc_angles, obs_x=sx, obs_y=sy)
    s = np.linalg.svd(A, compute_uv=False)
    assert s[0] / s[-1] > 1e6