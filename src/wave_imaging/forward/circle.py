from dataclasses import dataclass
import numpy as np
from scipy.special import h1vp, hankel1, jv, jvp
from wave_imaging.grid import Grid2D
from wave_imaging.waves import plane_wave


@dataclass(frozen=True)
class ScatteringField:
    """Incident, scattered, and total acoustic wavefields on a 2D grid."""

    u_incident: np.ndarray
    u_scattered: np.ndarray
    u_total: np.ndarray
    inside_mask: np.ndarray


def _truncation_order(ka: float) -> int:
    """Choose enough Fourier-Bessel modes for machine-precision convergence."""
    return int(max(15, np.ceil(ka + 4.0 * (ka ** (1.0 / 3.0)) + 10.0)))


def _modal_coefficients(k: float, radius: float, bc: str, n_max: int) -> np.ndarray:
    """Compute Fourier-Bessel scattering coefficients a_n for n = 0..n_max."""
    ka = k * radius
    ns = np.arange(n_max + 1)

    if bc == "soft":
        num = jv(ns, ka)
        den = hankel1(ns, ka)
    elif bc == "hard":
        num = jvp(ns, ka)
        den = h1vp(ns, ka)
    else:
        raise ValueError(f"Unsupported boundary condition '{bc}'. Use 'soft' or 'hard'.")

    return -(1j**ns) * (num / den)


def scatter_circle_points(
    x: np.ndarray,
    y: np.ndarray,
    k: float,
    radius: float = 0.7,
    angle_deg: float = 0.0,
    bc: str = "soft",
) -> np.ndarray:
    """Evaluate exact scattered field u_s(x, y) outside a circle of radius `radius`."""
    alpha = np.deg2rad(angle_deg)
    r = np.hypot(x, y)
    theta = np.arctan2(y, x)
    phi = theta - alpha

    n_max = _truncation_order(k * radius)
    coeffs = _modal_coefficients(k, radius, bc, n_max)
    safe_r = np.maximum(r, radius)

    u_s = np.zeros_like(r, dtype=np.complex128)
    for n in range(n_max + 1):
        weight = 1.0 if n == 0 else 2.0
        u_s += weight * coeffs[n] * hankel1(n, k * safe_r) * np.cos(n * phi)

    return np.where(r >= radius - 1e-12, u_s, 0.0 + 0.0j)


def scatter_circle(
    grid: Grid2D,
    k: float,
    radius: float = 0.7,
    angle_deg: float = 0.0,
    bc: str = "soft",
) -> ScatteringField:
    """Compute incident, scattered, and total fields around a circular obstacle."""
    u_inc = plane_wave(grid, k=k, angle_deg=angle_deg)
    u_scat = scatter_circle_points(
        grid.X, grid.Y, k=k, radius=radius, angle_deg=angle_deg, bc=bc
    )
    inside = grid.R < radius
    u_tot = np.where(inside, 0.0 + 0.0j, u_inc + u_scat)
    return ScatteringField(
        u_incident=u_inc, u_scattered=u_scat, u_total=u_tot, inside_mask=inside
    )


def circle_far_field(
    obs_angles: np.ndarray,
    k: float,
    radius: float = 0.7,
    angle_deg: float = 0.0,
    bc: str = "soft",
) -> np.ndarray:
    """Compute exact 2D far-field pattern u_inf(obs_angles; incident_angle)."""
    alpha = np.deg2rad(angle_deg)
    phi = obs_angles - alpha

    n_max = _truncation_order(k * radius)
    coeffs = _modal_coefficients(k, radius, bc, n_max)

    prefactor = np.sqrt(2.0 / (np.pi * k)) * np.exp(-1j * np.pi / 4.0)
    total = np.zeros_like(obs_angles, dtype=np.complex128)
    for n in range(n_max + 1):
        weight = 1.0 if n == 0 else 2.0
        c_n = ((-1j) ** n) * coeffs[n]
        total += weight * c_n * np.cos(n * phi)

    return prefactor * total
