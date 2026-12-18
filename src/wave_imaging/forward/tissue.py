from dataclasses import dataclass
import numpy as np
from scipy.special import hankel1
from wave_imaging.grid import Grid2D
from wave_imaging.waves import plane_wave


@dataclass(frozen=True)
class TissueScatteringResult:
    """Internal solution of a 2D penetrable tissue scattering simulation."""

    k: float
    h: float
    angle_deg: float
    src_x: np.ndarray
    src_y: np.ndarray
    contrast: np.ndarray
    u_internal: np.ndarray


def make_tissue_phantom(grid: Grid2D) -> np.ndarray:
    """Create a synthetic 2D biological phantom contrast m(x) = (c0/c(x))^2 - 1.

    Contains an elliptical soft-tissue organ (+0.20), a denser tumor (+0.65),
    and a lower-contrast fluid cyst (-0.15).
    """
    m = np.zeros_like(grid.X, dtype=np.float64)

    # Background elliptical organ
    organ = ((grid.X / 0.95) ** 2 + (grid.Y / 0.72) ** 2) <= 1.0
    m[organ] = 0.20

    # Dense circular tumor inclusion
    tumor = ((grid.X - 0.30) ** 2 + (grid.Y - 0.18) ** 2) <= 0.26**2
    m[tumor] = 0.65

    # Fluid-filled cyst inclusion
    cyst = ((grid.X + 0.38) ** 2 + (grid.Y + 0.15) ** 2) <= 0.22**2
    m[cyst] = -0.15

    return m


def _richmond_diagonal(k: float, h: float) -> complex:
    """Exact self-interaction integral of Phi(0, y) over an equal-area disk."""
    a_eq = h / np.sqrt(np.pi)
    ka = k * a_eq
    return complex(((0.5j * np.pi * ka) * hankel1(1, ka) - 1.0) / (k**2))


def _green_matrix(x: np.ndarray, y: np.ndarray, k: float, h: float) -> np.ndarray:
    """Assemble the M x M Lippmann-Schwinger volume Green's matrix on active pixels."""
    dx = x[:, None] - x[None, :]
    dy = y[:, None] - y[None, :]
    dist = np.hypot(dx, dy)

    safe_dist = np.where(dist > 0.0, dist, 1.0)
    G = (h**2) * (0.25j) * hankel1(0, k * safe_dist)
    np.fill_diagonal(G, _richmond_diagonal(k, h))
    return G


def solve_lippmann_schwinger(
    grid: Grid2D,
    contrast: np.ndarray,
    k: float,
    angle_deg: float = 0.0,
) -> TissueScatteringResult:
    """Solve exact multiple scattering: (I - k^2 G diag(m)) u = u_inc on support."""
    active = np.abs(contrast) > 1e-12
    src_x = grid.X[active]
    src_y = grid.Y[active]
    m_vec = contrast[active].astype(np.complex128)

    u_inc_full = plane_wave(grid, k=k, angle_deg=angle_deg)
    u_inc_vec = u_inc_full[active]

    if src_x.size == 0:
        return TissueScatteringResult(
            k=k, h=grid.h, angle_deg=angle_deg,
            src_x=src_x, src_y=src_y, contrast=m_vec, u_internal=u_inc_vec,
        )

    G = _green_matrix(src_x, src_y, k=k, h=grid.h)
    system = np.eye(src_x.size, dtype=np.complex128) - (k**2) * (G * m_vec[None, :])
    u_internal = np.linalg.solve(system, u_inc_vec)

    return TissueScatteringResult(
        k=k, h=grid.h, angle_deg=angle_deg,
        src_x=src_x, src_y=src_y, contrast=m_vec, u_internal=u_internal,
    )


def solve_born(
    grid: Grid2D,
    contrast: np.ndarray,
    k: float,
    angle_deg: float = 0.0,
) -> TissueScatteringResult:
    """First-order Born approximation: replace internal total field u with u_inc."""
    active = np.abs(contrast) > 1e-12
    src_x = grid.X[active]
    src_y = grid.Y[active]
    m_vec = contrast[active].astype(np.complex128)
    u_inc_vec = plane_wave(grid, k=k, angle_deg=angle_deg)[active]

    return TissueScatteringResult(
        k=k, h=grid.h, angle_deg=angle_deg,
        src_x=src_x, src_y=src_y, contrast=m_vec, u_internal=u_inc_vec,
    )


def scattered_at_points(
    result: TissueScatteringResult,
    obs_x: np.ndarray,
    obs_y: np.ndarray,
    chunk_size: int = 512,
) -> np.ndarray:
    """Evaluate scattered field u_s(obs_x, obs_y) from a solved tissue result."""
    shape = np.shape(obs_x)
    ox = np.ravel(obs_x)
    oy = np.ravel(obs_y)
    u_s = np.zeros(ox.size, dtype=np.complex128)

    if result.src_x.size == 0:
        return u_s.reshape(shape)

    weights = (result.k**2) * result.contrast * result.u_internal
    diag_val = _richmond_diagonal(result.k, result.h)
    cell_area = result.h**2
    self_tol = 0.5 * result.h

    for start in range(0, ox.size, chunk_size):
        stop = min(start + chunk_size, ox.size)
        dx = ox[start:stop, None] - result.src_x[None, :]
        dy = oy[start:stop, None] - result.src_y[None, :]
        dist = np.hypot(dx, dy)

        is_self = dist < self_tol
        safe_dist = np.where(is_self, 1.0, dist)
        kernel = np.where(is_self, diag_val, cell_area * 0.25j * hankel1(0, result.k * safe_dist))
        u_s[start:stop] = kernel @ weights

    return u_s.reshape(shape)


def tissue_far_field(
    result: TissueScatteringResult, obs_angles: np.ndarray
) -> np.ndarray:
    """Compute exact 2D far-field pattern u_inf(obs_angles) for the tissue result."""
    if result.src_x.size == 0:
        return np.zeros_like(obs_angles, dtype=np.complex128)

    prefactor = (result.k**2) * np.exp(1j * np.pi / 4.0) / np.sqrt(8.0 * np.pi * result.k)
    phase = np.cos(obs_angles)[:, None] * result.src_x[None, :] + np.sin(obs_angles)[:, None] * result.src_y[None, :]
    weights = (result.h**2) * result.contrast * result.u_internal
    return prefactor * (np.exp(-1j * result.k * phase) @ weights)