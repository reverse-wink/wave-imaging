import numpy as np
from scipy.special import hankel1
from wave_imaging.grid import Grid2D


def wavenumber(frequency_hz: float, sound_speed: float = 1540.0) -> float:
    """Convert frequency (Hz) and tissue speed (m/s) into wavenumber k = 2*pi*f/c."""
    return 2.0 * np.pi * frequency_hz / sound_speed


def wavelength(k: float) -> float:
    """Distance between two wave peaks: lambda = 2*pi / k."""
    return 2.0 * np.pi / k


def plane_wave(grid: Grid2D, k: float, angle_deg: float = 0.0) -> np.ndarray:
    """Create a flat 2D ultrasound beam moving in direction `angle_deg`."""
    theta = np.deg2rad(angle_deg)
    dx, dy = np.cos(theta), np.sin(theta)
    return np.exp(1j * k * (grid.X * dx + grid.Y * dy))


def point_source(
    grid: Grid2D,
    k: float,
    source_xy: tuple[float, float] = (0.0, 0.0),
    eps: float = 1e-6,
) -> np.ndarray:
    """Create an outgoing circular ripple Phi(x, y) = (i/4) * H_0^(1)(k|x - y|)."""
    sx, sy = source_xy
    dist = np.hypot(grid.X - sx, grid.Y - sy)
    safe_dist = np.maximum(dist, eps)
    return (1j / 4.0) * hankel1(0, k * safe_dist)


def snapshot(field: np.ndarray, phase: float = 0.0) -> np.ndarray:
    """Turn a complex wave array into a real picture at time phase omega*t."""
    return np.real(field * np.exp(-1j * phase))