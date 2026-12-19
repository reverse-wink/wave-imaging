from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass
class RegularizationChoice:
    method: str
    alpha: float
    residual_norm: float
    solution_norm: float
    feasible: bool = True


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
    """Relative Frobenius asymmetry ||S - S^T||_F / ||S||_F for reciprocal matrices."""
    denom = float(np.linalg.norm(scatter_matrix))
    if denom == 0.0:
        return 0.0
    return float(np.linalg.norm(scatter_matrix - scatter_matrix.T) / denom)


def reciprocity_residual_angular(
    scatter_matrix: np.ndarray,
    angles: np.ndarray,
    phase_shift_rad: float = 0.0,
) -> float:
    """Check reciprocity S(theta_obs, theta_inc) vs S^T(theta_inc + shift, theta_obs + shift)."""
    angles_arr = np.asarray(angles, dtype=np.float64)
    n = angles_arr.size
    if scatter_matrix.shape != (n, n):
        raise ValueError(f"Expected square matrix of shape ({n}, {n}), got {scatter_matrix.shape}.")
    denom = float(np.linalg.norm(scatter_matrix))
    if denom == 0.0:
        return 0.0

    def nearest_idx(target: np.ndarray) -> np.ndarray:
        diff = np.angle(np.exp(1j * (target[:, None] - angles_arr[None, :])))
        return np.argmin(np.abs(diff), axis=1)

    idx_shifted = nearest_idx(angles_arr + phase_shift_rad)
    swapped = scatter_matrix.T[np.ix_(idx_shifted, idx_shifted)]
    return float(np.linalg.norm(scatter_matrix - swapped) / denom)


def solve_tikhonov_complex(
    operator: np.ndarray,
    data: np.ndarray,
    alpha: float,
    prior_weight: np.ndarray | None = None,
    method: str = "normal",
) -> np.ndarray:
    """Solve argmin_m ||A m - b||_2^2 + alpha ||W^{1/2} m||_2^2 in complex least squares."""
    n_cols = operator.shape[1]
    if method == "lstsq":
        if prior_weight is None:
            w_sqrt = np.full(n_cols, np.sqrt(max(float(alpha), 0.0)), dtype=np.float64)
        else:
            w_sqrt = np.sqrt(np.maximum(np.asarray(prior_weight, dtype=np.float64), 0.0) * max(float(alpha), 0.0))
        aug_a = np.vstack([operator, np.diag(w_sqrt).astype(operator.dtype, copy=False)])
        aug_b = np.concatenate([data, np.zeros(n_cols, dtype=np.complex128)])
        sol, _, _, _ = np.linalg.lstsq(aug_a, aug_b, rcond=None)
        return sol

    if method != "normal":
        raise ValueError(f"Unsupported Tikhonov solver method '{method}'. Use 'normal' or 'lstsq'.")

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
        candidates.append(RegularizationChoice("morozov", float(alpha), res, sol, feasible=True))

    res_min = min(c.residual_norm for c in candidates)
    res_max = max(c.residual_norm for c in candidates)
    feasible = (res_min <= target <= res_max)

    best = min(candidates, key=lambda c: abs(c.residual_norm - target))
    return RegularizationChoice("morozov", best.alpha, best.residual_norm, best.solution_norm, feasible=feasible)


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
        choices.append(RegularizationChoice("l_curve", float(alpha), r, s, feasible=True))

    x = np.log(np.array(residuals))
    y = np.log(np.array(norms))
    dx = np.gradient(x)
    ddx = np.gradient(dx)
    dy = np.gradient(y)
    ddy = np.gradient(dy)
    curvature = np.abs(dx * ddy - ddx * dy) / np.maximum((dx * dx + dy * dy) ** 1.5, 1e-12)
    best_idx = int(np.argmax(curvature[1:-1]) + 1) if len(curvature) > 2 else 0
    return choices[best_idx]


def solve_irls_magnitude_weighted(
    operator: np.ndarray,
    data: np.ndarray,
    alpha: float,
    n_iters: int = 8,
    eps: float = 1e-2,
) -> np.ndarray:
    """Diagonal IRLS magnitude-weighted Tikhonov baseline (NOT spatial TV)."""
    m = np.zeros(operator.shape[1], dtype=np.complex128)
    for _ in range(n_iters):
        weights = 1.0 / np.sqrt(np.abs(m) ** 2 + eps ** 2)
        weights = weights / max(float(np.mean(weights)), 1e-12)
        m = solve_tikhonov_complex(operator, data, alpha=alpha, prior_weight=weights)
    return m


def solve_irls_tv_proxy(
    operator: np.ndarray,
    data: np.ndarray,
    alpha: float,
    n_iters: int = 8,
    eps: float = 1e-2,
) -> np.ndarray:
    """Backward-compatible alias for `solve_irls_magnitude_weighted` (no spatial gradient)."""
    return solve_irls_magnitude_weighted(operator, data, alpha=alpha, n_iters=n_iters, eps=eps)


def _grad2d(u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    gx = np.zeros_like(u)
    gy = np.zeros_like(u)
    gx[:, :-1] = u[:, 1:] - u[:, :-1]
    gy[:-1, :] = u[1:, :] - u[:-1, :]
    return gx, gy


def _div2d(px: np.ndarray, py: np.ndarray) -> np.ndarray:
    div = np.zeros_like(px)
    div[:, 0] = px[:, 0]
    div[:, 1:-1] = px[:, 1:-1] - px[:, :-2]
    div[:, -1] = -px[:, -2]

    div[0, :] += py[0, :]
    div[1:-1, :] += py[1:-1, :] - py[:-2, :]
    div[-1, :] += -py[-2, :]
    return div


def solve_tv_chambolle_pock(
    operator: np.ndarray,
    data: np.ndarray,
    shape: tuple[int, int],
    tv_weight: float = 1e-2,
    n_iters: int = 120,
    tol: float = 1e-6,
) -> tuple[np.ndarray, list[float]]:
    """Solve 0.5 * ||A m - b||_2^2 + tv_weight * ||grad(m)||_{2,1} for real contrast m."""
    ny, nx = shape
    n_pix = ny * nx
    if operator.shape[1] != n_pix:
        raise ValueError(f"Operator columns ({operator.shape[1]}) != prod(shape) ({n_pix}).")

    # Estimate ||K||_2 for K = [A; tv_weight * grad] via power iteration on real-stacked operator
    a_real = np.vstack([operator.real, operator.imag])
    b_real = np.concatenate([data.real, data.imag])

    rng = np.random.default_rng(0)
    v = rng.standard_normal(n_pix)
    v /= max(float(np.linalg.norm(v)), 1e-12)
    k_norm_sq = 1.0
    for _ in range(12):
        av = a_real @ v
        gx, gy = _grad2d(v.reshape(ny, nx))
        ata_v = a_real.T @ av
        div_v = -_div2d(tv_weight * gx, tv_weight * gy).ravel()
        kv = ata_v + div_v
        k_norm_sq = max(float(np.linalg.norm(kv)), 1e-12)
        v = kv / k_norm_sq

    sigma = 0.5 / np.sqrt(k_norm_sq)
    tau = 0.5 / np.sqrt(k_norm_sq)

    x = np.zeros((ny, nx), dtype=np.float64)
    x_bar = x.copy()
    p_data = np.zeros(a_real.shape[0], dtype=np.float64)
    px = np.zeros((ny, nx), dtype=np.float64)
    py = np.zeros((ny, nx), dtype=np.float64)

    objectives: list[float] = []
    for _ in range(n_iters):
        # Dual updates
        r_dual = p_data + sigma * (a_real @ x_bar.ravel() - b_real)
        p_data = r_dual / (1.0 + sigma)

        gx, gy = _grad2d(x_bar)
        qx = px + sigma * tv_weight * gx
        qy = py + sigma * tv_weight * gy
        norm_q = np.maximum(np.hypot(qx, qy), tv_weight)
        px = qx * (tv_weight / norm_q)
        py = qy * (tv_weight / norm_q)

        # Primal update
        x_prev = x.copy()
        grad_term = (a_real.T @ p_data).reshape(ny, nx) - _div2d(tv_weight * px, tv_weight * py)
        x = x_prev - tau * grad_term
        x_bar = 2.0 * x - x_prev

        gx_x, gy_x = _grad2d(x)
        tv_val = float(np.sum(np.hypot(gx_x, gy_x)))
        data_val = 0.5 * float(np.linalg.norm(a_real @ x.ravel() - b_real) ** 2)
        objectives.append(data_val + tv_weight * tv_val)

        denom = max(float(np.linalg.norm(x_prev)), 1e-12)
        if float(np.linalg.norm(x - x_prev)) / denom < tol:
            break

    return x.ravel(), objectives
