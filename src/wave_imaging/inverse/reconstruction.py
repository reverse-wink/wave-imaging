import numpy as np
from scipy.special import hankel1
from wave_imaging.forward.tissue import (
    scattered_at_points,
    solve_born,
    solve_lippmann_schwinger,
)
from wave_imaging.grid import Grid2D
from wave_imaging.inverse.regularization import tikhonov_solve
from wave_imaging.waves import plane_wave


def collect_multistatic_data(
    grid: Grid2D,
    contrast: np.ndarray,
    k: float,
    inc_angles_deg: np.ndarray,
    obs_x: np.ndarray,
    obs_y: np.ndarray,
    mode: str = "exact",
) -> np.ndarray:
    """Simulate scattered sensor readings for multiple illumination angles.

    Returns array of shape (len(inc_angles_deg), len(obs_x)).
    """
    solver = solve_lippmann_schwinger if mode == "exact" else solve_born
    data = np.zeros((len(inc_angles_deg), len(obs_x)), dtype=np.complex128)
    for idx, angle in enumerate(inc_angles_deg):
        res = solver(grid, contrast, k=k, angle_deg=float(angle))
        data[idx] = scattered_at_points(res, obs_x, obs_y)
    return data


def build_scattering_operator(
    inv_grid: Grid2D,
    k: float,
    inc_angles_deg: np.ndarray,
    obs_x: np.ndarray,
    obs_y: np.ndarray,
    internal_fields: list[np.ndarray] | None = None,
) -> np.ndarray:
    """Assemble linear matrix A mapping flattened contrast m -> sensor echoes u_s."""
    px = inv_grid.X.ravel()
    py = inv_grid.Y.ravel()

    dx = obs_x[:, None] - px[None, :]
    dy = obs_y[:, None] - py[None, :]
    dist = np.maximum(np.hypot(dx, dy), 1e-6)
    g_obs = (k**2) * (inv_grid.h**2) * (0.25j) * hankel1(0, k * dist)

    blocks = []
    for idx, angle in enumerate(inc_angles_deg):
        if internal_fields is None:
            u_int = plane_wave(inv_grid, k=k, angle_deg=float(angle)).ravel()
        else:
            u_int = internal_fields[idx].ravel()
        blocks.append(g_obs * u_int[None, :])

    return np.vstack(blocks)


def _stack_real_system(A: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Convert complex linear system into real equations to enforce real tissue contrast."""
    A_real = np.vstack([A.real, A.imag])
    b_real = np.concatenate([b.real, b.imag])
    return A_real, b_real


def reconstruct_born(
    inv_grid: Grid2D,
    data: np.ndarray,
    k: float,
    inc_angles_deg: np.ndarray,
    obs_x: np.ndarray,
    obs_y: np.ndarray,
    alpha: float = 1e-2,
) -> np.ndarray:
    """Single-step linearized Born image reconstruction with Tikhonov regularization."""
    A = build_scattering_operator(inv_grid, k, inc_angles_deg, obs_x, obs_y)
    A_real, b_real = _stack_real_system(A, data.ravel())
    m_flat = tikhonov_solve(A_real, b_real, alpha=alpha)
    return m_flat.reshape(inv_grid.X.shape)


def reconstruct_born_iterative(
    inv_grid: Grid2D,
    data: np.ndarray,
    k: float,
    inc_angles_deg: np.ndarray,
    obs_x: np.ndarray,
    obs_y: np.ndarray,
    alpha: float = 2e-2,
    n_iters: int = 4,
) -> tuple[np.ndarray, list[float]]:
    """Born Iterative Method (BIM): repeatedly updates internal total fields for multiple scattering."""
    internal_fields: list[np.ndarray] | None = None
    m_est = np.zeros_like(inv_grid.X, dtype=np.float64)
    data_norm = float(np.linalg.norm(data))
    misfit_history: list[float] = []

    for it in range(n_iters):
        A = build_scattering_operator(
            inv_grid, k, inc_angles_deg, obs_x, obs_y, internal_fields=internal_fields
        )
        A_real, b_real = _stack_real_system(A, data.ravel())
        m_est = tikhonov_solve(A_real, b_real, alpha=alpha).reshape(inv_grid.X.shape)

        # Evaluate exact nonlinear Lippmann-Schwinger forward response of current estimate
        pred = np.zeros_like(data)
        next_fields: list[np.ndarray] = []
        for idx, angle in enumerate(inc_angles_deg):
            ang = float(angle)
            res = solve_lippmann_schwinger(inv_grid, m_est, k=k, angle_deg=ang)
            pred[idx] = scattered_at_points(res, obs_x, obs_y)
            if it < n_iters - 1:
                u_inc = plane_wave(inv_grid, k=k, angle_deg=ang)
                u_s_grid = scattered_at_points(res, inv_grid.X, inv_grid.Y)
                next_fields.append(u_inc + u_s_grid)

        misfit_history.append(float(np.linalg.norm(pred - data) / data_norm))
        internal_fields = next_fields

    return m_est, misfit_history