from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Grid2D:
    """Uniform 2D coordinate grid with both (X, Y) and polar (R, Theta) coordinates."""

    X: np.ndarray
    Y: np.ndarray
    R: np.ndarray
    Theta: np.ndarray
    h: float


def make_grid(limit: float = 3.0, n_points: int = 201) -> Grid2D:
    """Build a square 2D grid covering [-limit, limit] in both x and y."""
    axis = np.linspace(-limit, limit, n_points)
    h = float(axis[1] - axis[0])
    X, Y = np.meshgrid(axis, axis)
    R = np.hypot(X, Y)
    Theta = np.arctan2(Y, X)
    return Grid2D(X=X, Y=Y, R=R, Theta=Theta, h=h)


def sensor_ring(
    radius: float = 2.5, n_sensors: int = 64
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (x, y, angles) for sensors evenly spaced on a circle."""
    angles = np.linspace(0.0, 2.0 * np.pi, n_sensors, endpoint=False)
    sx = radius * np.cos(angles)
    sy = radius * np.sin(angles)
    return sx, sy, angles