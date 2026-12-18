from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass
class RegularizationChoice:
    method: str
    alpha: float
    residual_norm: float
    solution_norm: float


def relative_l2_error(estimate: np.ndarray, truth: np.ndarray) -> float:
    denom = float(np.linalg.norm(truth))
    if denom == 0.0:
        return float(np.linalg.norm(estimate))
    return float(np.linalg.norm(estimate - truth) / denom)


def support_iou(estimate: np.ndarray, truth: np.ndarray, threshold_frac: float = 0.25) -> float:
    truth_scale = float(np.max(np.abs(truth)))
    est_scale = float(np.max(np.abs(estimate)))
    if truth_scale == 0.0:
        return 1.0 if est_scale == 0.0 else 0.0
    est_mask = np.abs(estimate) >= threshold_frac * est_scale
    tru_mask = np.abs(truth) >= threshold_frac * truth_scale
    union = np.logical_or(est_mask, tru_mask).sum()
    if union == 0:
        return 1.0
    return float(np.logical_and(est_mask, tru_mask).sum() / union)


def reciprocity_residual(scatter_matrix: np.ndarray) -> float:
    denom = float(np.linalg.norm(scatter_matrix))
    if denom == 0.0:
        return 0.0
    return float(np.linalg.norm(scatter_matrix - scatter_matrix.T) / denom)


def solve_tikhonov_complex(
    operator: np.ndarray,
    data: np.ndarray,
    alpha: float,
    prior_weight: np.ndarray | None = None,
) -> np.ndarray:
    """Solve argmin_m ||A m - b||_2^2 + alpha ||W m||_2^2 in complex least squares."""
    n_cols = operator.shape[1]
    reg = np.eye(n_cols, dtype=operator.dtype) if prior_weight is None else np.diag(prior_weight)
    gram = operator.conj().T @ operator + alpha * reg
    rhs = operator.conj().T @ data
    return np.linalg.solve(gram, rhs)


def select_alpha_morozov(
    operator: np.ndarray,
    data: np.ndarray,
    alphas: np.ndarray,
    noise_norm: float,
    tau: float = 1.05,
) -> RegularizationChoice:
    target = tau * noise_norm
    candidates: list[RegularizationChoice] = []
    for alpha in alphas:
        m = solve_tikhonov_complex(operator, data, float(alpha))
        res = float(np.linalg.norm(operator @ m - data))
        sol = float(np.linalg.norm(m))
        candidates.append(RegularizationChoice("morozov", float(alpha), res, sol))

    # Pick the candidate whose residual sits closest to the discrepancy target
    best = min(candidates, key=lambda c: abs(c.residual_norm - target))
    return RegularizationChoice("morozov", best.alpha, best.residual_norm, best.solution_norm)


def select_alpha_l_curve(
    operator: np.ndarray,
    data: np.ndarray,
    alphas: np.ndarray,
) -> RegularizationChoice:
    residuals: list[float] = []
    norms: list[float] = []
    choices: list[RegularizationChoice] = []

    for alpha in alphas:
        m = solve_tikhonov_complex(operator, data, float(alpha))
        r = max(float(np.linalg.norm(operator @ m - data)), 1e-12)
        s = max(float(np.linalg.norm(m)), 1e-12)
        residuals.append(r)
        norms.append(s)
        choices.append(RegularizationChoice("l_curve", float(alpha), r, s))

    x = np.log(np.array(residuals))
    y = np.log(np.array(norms))
    dx = np.gradient(x)
    ddx = np.gradient(dx)
    dy = np.gradient(y)
    ddy = np.gradient(dy)
    curvature = np.abs(dx * ddy - ddx * dy) / np.maximum((dx * dx + dy * dy) ** 1.5, 1e-12)
    best_idx = int(np.argmax(curvature[1:-1]) + 1) if len(curvature) > 2 else 0
    return choices[best_idx]


def solve_irls_tv_proxy(
    operator: np.ndarray,
    data: np.ndarray,
    alpha: float,
    n_iters: int = 8,
    eps: float = 1e-2,
) -> np.ndarray:
    """Diagonal IRLS magnitude-weighted regularization as an edge-preserving L2 baseline."""
    m = np.zeros(operator.shape[1], dtype=np.complex128)
    for _ in range(n_iters):
        weights = 1.0 / np.sqrt(np.abs(m) ** 2 + eps ** 2)
        weights = weights / max(float(np.mean(weights)), 1e-12)
        m = solve_tikhonov_complex(operator, data, alpha=alpha, prior_weight=weights)
    return m
