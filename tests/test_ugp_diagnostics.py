import numpy as np

from wave_imaging.inverse.ugp_diagnostics import (
    reciprocity_residual,
    relative_l2_error,
    select_alpha_l_curve,
    select_alpha_morozov,
    solve_tikhonov_complex,
    support_iou,
)


def test_reciprocity_residual_symmetric() -> None:
    mat = np.array([[1.0 + 0.2j, 0.5 - 0.1j], [0.5 - 0.1j, 2.0 + 0.0j]])
    assert reciprocity_residual(mat) == 0.0


def test_parameter_selection_handles_noise() -> None:
    rng = np.random.default_rng(7)
    op = rng.standard_normal((24, 16)) + 0.2j * rng.standard_normal((24, 16))
    truth = np.zeros(16)
    truth[4:8] = 1.0
    clean = op @ truth
    noise = 0.03 * np.linalg.norm(clean) * (rng.standard_normal(24) / np.sqrt(24))
    data = clean + noise
    alphas = np.logspace(-4, 0, 15)

    mor = select_alpha_morozov(op, data, alphas, noise_norm=float(np.linalg.norm(noise)))
    lcur = select_alpha_l_curve(op, data, alphas)
    est = solve_tikhonov_complex(op, data, mor.alpha)

    assert np.isfinite(mor.alpha) and mor.alpha > 0
    assert np.isfinite(lcur.alpha) and lcur.alpha > 0
    assert relative_l2_error(est.real, truth) < 1.5
    assert 0.0 <= support_iou(est.real, truth) <= 1.0
import numpy as np

from wave_imaging.inverse.ugp_diagnostics import (
    relative_l2_error,
    select_alpha_morozov,
    solve_tikhonov_complex,
)


def test_non_inverse_crime_mismatch_still_selects_alpha() -> None:
    rng = np.random.default_rng(19)
    angles = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)

    # Fine-grid truth/operator for synthetic observations (avoids inverse crime)
    fine_1d = np.linspace(-1.0, 1.0, 12)
    fx, fy = np.meshgrid(fine_1d, fine_1d)
    fpts = np.column_stack([fx.ravel(), fy.ravel()])
    fdist = np.hypot(fpts[:, 0:1] - 2.0 * np.cos(angles)[None, :], fpts[:, 1:2] - 2.0 * np.sin(angles)[None, :]) + 0.25
    fine_op = (np.exp(1j * 4.0 * fdist) / np.sqrt(fdist)).T / fpts.shape[0]
    fine_truth = (np.linalg.norm(fpts - np.array([0.2, 0.1]), axis=1) < 0.35).astype(np.float64) * 0.5
    obs = fine_op @ fine_truth.astype(np.complex128)

    # Coarser inversion grid/operator
    coarse_1d = np.linspace(-1.0, 1.0, 8)
    cx, cy = np.meshgrid(coarse_1d, coarse_1d)
    cpts = np.column_stack([cx.ravel(), cy.ravel()])
    cdist = np.hypot(cpts[:, 0:1] - 2.0 * np.cos(angles)[None, :], cpts[:, 1:2] - 2.0 * np.sin(angles)[None, :]) + 0.25
    coarse_op = (np.exp(1j * 4.0 * cdist) / np.sqrt(cdist)).T / cpts.shape[0]
    coarse_truth = (np.linalg.norm(cpts - np.array([0.2, 0.1]), axis=1) < 0.35).astype(np.float64) * 0.5

    noise_est = 0.02 * float(np.linalg.norm(obs))
    alphas = float(np.linalg.norm(coarse_op, ord=2) ** 2) * np.logspace(-8, -1, 20)
    choice = select_alpha_morozov(coarse_op, obs, alphas, noise_norm=noise_est)
    est = solve_tikhonov_complex(coarse_op, obs, choice.alpha)

    assert np.isfinite(choice.alpha) and choice.alpha > 0
    assert relative_l2_error(est.real, coarse_truth) < 2.0
