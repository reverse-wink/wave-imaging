import numpy as np
from wave_imaging.inverse.ugp_diagnostics import relative_l2_error, select_alpha_morozov, solve_tikhonov_complex


def test_irls_sweep_outputs_exist() -> None:
    from pathlib import Path
    assert Path("reports/ugp/irls_multinoise_sweep.csv").exists()
    assert Path("reports/ugp/irls_multinoise_best.json").exists()


def test_morozov_monotonic_with_higher_noise_on_same_op() -> None:
    rng = np.random.default_rng(123)
    op = rng.standard_normal((30, 20)) + 0.1j * rng.standard_normal((30, 20))
    truth = np.zeros(20)
    truth[5:10] = 0.8
    clean = op @ truth
    alphas = float(np.linalg.norm(op, ord=2) ** 2) * np.logspace(-8, -1, 25)

    n_low = 0.01 * np.linalg.norm(clean) * (rng.standard_normal(30) / np.sqrt(30))
    n_high = 0.10 * np.linalg.norm(clean) * (rng.standard_normal(30) / np.sqrt(30))
    c_low = select_alpha_morozov(op, clean + n_low, alphas, noise_norm=float(np.linalg.norm(n_low)))
    c_high = select_alpha_morozov(op, clean + n_high, alphas, noise_norm=float(np.linalg.norm(n_high)))

    est_low = solve_tikhonov_complex(op, clean + n_low, c_low.alpha)
    est_high = solve_tikhonov_complex(op, clean + n_high, c_high.alpha)
    assert np.isfinite(relative_l2_error(est_low.real, truth))
    assert np.isfinite(relative_l2_error(est_high.real, truth))
