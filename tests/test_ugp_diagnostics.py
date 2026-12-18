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
