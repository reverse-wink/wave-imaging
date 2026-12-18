import numpy as np
from scipy.optimize import brentq


def add_relative_noise(
    data: np.ndarray, noise_level: float = 0.02, seed: int | None = 42
) -> np.ndarray:
    """Add complex Gaussian noise scaled to `noise_level * ||data||_2`."""
    if noise_level <= 0.0:
        return data.copy()

    rng = np.random.default_rng(seed)
    raw_noise = rng.standard_normal(data.shape) + 1j * rng.standard_normal(data.shape)
    scale = noise_level * np.linalg.norm(data) / np.linalg.norm(raw_noise)
    return data + scale * raw_noise


def tikhonov_solve(A: np.ndarray, b: np.ndarray, alpha: float) -> np.ndarray:
    """Solve min_x ||A x - b||_2^2 + alpha ||x||_2^2 stably via SVD."""
    U, s, Vh = np.linalg.svd(A, full_matrices=False)
    utb = U.conj().T @ b
    filters = s / (s**2 + alpha)
    return Vh.conj().T @ (filters * utb)


def morozov_alpha(
    A: np.ndarray,
    b: np.ndarray,
    noise_norm: float,
    tau: float = 1.05,
    alpha_bounds: tuple[float, float] = (1e-12, 1e4),
) -> float:
    """Choose Tikhonov alpha via Morozov's Discrepancy Principle: ||A x_a - b|| = tau * delta."""
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    utb = U.conj().T @ b
    utb_sq = np.abs(utb) ** 2
    b_norm_sq = float(np.vdot(b, b).real)
    r_perp_sq = max(0.0, b_norm_sq - float(np.sum(utb_sq)))

    target_sq = (tau * noise_norm) ** 2
    if target_sq <= r_perp_sq:
        return alpha_bounds[0]
    if target_sq >= b_norm_sq:
        return alpha_bounds[1]

    def discrepancy(log_alpha: float) -> float:
        alpha = 10.0**log_alpha
        weights = (alpha / (s**2 + alpha)) ** 2
        return r_perp_sq + float(np.sum(weights * utb_sq)) - target_sq

    lo, hi = np.log10(alpha_bounds[0]), np.log10(alpha_bounds[1])
    if discrepancy(lo) >= 0.0:
        return alpha_bounds[0]
    if discrepancy(hi) <= 0.0:
        return alpha_bounds[1]

    best_log = brentq(discrepancy, lo, hi, xtol=1e-10)
    return float(10.0**best_log)