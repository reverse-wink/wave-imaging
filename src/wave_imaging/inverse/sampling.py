import numpy as np
from wave_imaging.forward.circle import circle_far_field
from wave_imaging.forward.tissue import solve_lippmann_schwinger, tissue_far_field
from wave_imaging.grid import Grid2D


def circle_far_field_matrix(
    k: float,
    radius: float = 0.75,
    center: tuple[float, float] = (0.0, 0.0),
    n_angles: int = 48,
    bc: str = "soft",
) -> tuple[np.ndarray, np.ndarray]:
    """Build far-field matrix U[i, j] = u_inf(theta_i; d_j) for a shifted circular obstacle."""
    angles = np.linspace(0.0, 2.0 * np.pi, n_angles, endpoint=False)
    cx, cy = center
    x_dot_c = np.cos(angles) * cx + np.sin(angles) * cy

    U = np.zeros((n_angles, n_angles), dtype=np.complex128)
    for j, alpha in enumerate(angles):
        u_inf_0 = circle_far_field(
            angles, k=k, radius=radius, angle_deg=float(np.rad2deg(alpha)), bc=bc
        )
        d_dot_c = np.cos(alpha) * cx + np.sin(alpha) * cy
        U[:, j] = np.exp(1j * k * (d_dot_c - x_dot_c)) * u_inf_0

    return U, angles


def tissue_far_field_matrix(
    grid: Grid2D,
    contrast: np.ndarray,
    k: float,
    n_angles: int = 32,
) -> tuple[np.ndarray, np.ndarray]:
    """Build exact Lippmann-Schwinger far-field matrix U[i, j] = u_inf(theta_i; d_j)."""
    angles = np.linspace(0.0, 2.0 * np.pi, n_angles, endpoint=False)
    U = np.zeros((n_angles, n_angles), dtype=np.complex128)

    for j, alpha in enumerate(angles):
        res = solve_lippmann_schwinger(
            grid, contrast, k=k, angle_deg=float(np.rad2deg(alpha))
        )
        U[:, j] = tissue_far_field(res, angles)

    return U, angles


def linear_sampling_map(
    grid: Grid2D,
    far_field_matrix: np.ndarray,
    angles: np.ndarray,
    k: float,
    alpha: float | None = None,
) -> np.ndarray:
    """Compute Colton & Kirsch Linear Sampling indicator I(z) = 1 / ||g_z||_2.

    Solves F g_z = Phi_inf(., z) via Tikhonov-regularized SVD for every grid point z.
    Large values of I(z) indicate points inside the hidden scatterer.
    """
    n_angles = len(angles)
    F = (2.0 * np.pi / n_angles) * far_field_matrix
    U, s, _ = np.linalg.svd(F, full_matrices=False)

    reg_alpha = float((0.01 * s[0]) ** 2) if alpha is None else float(alpha)
    filters = s / (s**2 + reg_alpha)

    zx = grid.X.ravel()
    zy = grid.Y.ravel()
    phase = np.cos(angles)[:, None] * zx[None, :] + np.sin(angles)[:, None] * zy[None, :]
    prefactor = np.exp(1j * np.pi / 4.0) / np.sqrt(8.0 * np.pi * k)
    rhs = prefactor * np.exp(-1j * k * phase)

    ut_rhs = U.conj().T @ rhs
    g_norm = np.linalg.norm(filters[:, None] * ut_rhs, axis=0)
    return (1.0 / np.maximum(g_norm, 1e-15)).reshape(grid.X.shape)
