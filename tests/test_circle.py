import numpy as np
import pytest
from wave_imaging.forward.circle import circle_far_field, scatter_circle_points


def test_sound_soft_dirichlet_boundary_condition() -> None:
    """Total field u = u_i + u_s must vanish on r = a for a sound-soft circle."""
    k, radius, angle_deg = 6.0, 0.8, 35.0
    theta = np.linspace(0.0, 2.0 * np.pi, 128, endpoint=False)
    x = radius * np.cos(theta)
    y = radius * np.sin(theta)

    alpha = np.deg2rad(angle_deg)
    u_inc = np.exp(1j * k * (x * np.cos(alpha) + y * np.sin(alpha)))
    u_scat = scatter_circle_points(x, y, k=k, radius=radius, angle_deg=angle_deg, bc="soft")

    assert np.max(np.abs(u_inc + u_scat)) < 1e-12


def test_sound_hard_neumann_boundary_condition() -> None:
    """Normal derivative du/dr must vanish on r = a for a sound-hard circle."""
    k, radius, angle_deg = 5.0, 0.7, 20.0
    theta = np.linspace(0.0, 2.0 * np.pi, 128, endpoint=False)
    alpha = np.deg2rad(angle_deg)
    dr = 1e-5

    def eval_total(r_val: float) -> np.ndarray:
        x, y = r_val * np.cos(theta), r_val * np.sin(theta)
        u_i = np.exp(1j * k * (x * np.cos(alpha) + y * np.sin(alpha)))
        u_s = scatter_circle_points(x, y, k=k, radius=radius, angle_deg=angle_deg, bc="hard")
        return u_i + u_s

    # 2nd-order one-sided finite difference strictly outside r >= a
    du_dr = (-3.0 * eval_total(radius) + 4.0 * eval_total(radius + dr) - eval_total(radius + 2.0 * dr)) / (2.0 * dr)
    assert np.max(np.abs(du_dr)) < 1e-7


@pytest.mark.parametrize("bc", ["soft", "hard"])
def test_2d_optical_theorem_energy_conservation(bc: str) -> None:
    """Verify Colton & Kress 2D Optical Theorem: total scattered energy = forward extinction."""
    k, radius, angle_deg = 7.0, 0.9, 40.0
    n_angles = 256
    obs = np.linspace(0.0, 2.0 * np.pi, n_angles, endpoint=False)

    u_inf = circle_far_field(obs, k=k, radius=radius, angle_deg=angle_deg, bc=bc)
    scattered_power = (2.0 * np.pi / n_angles) * np.sum(np.abs(u_inf) ** 2)

    forward_val = circle_far_field(
        np.array([np.deg2rad(angle_deg)]), k=k, radius=radius, angle_deg=angle_deg, bc=bc
    )[0]
    extinction = -np.sqrt(8.0 * np.pi / k) * np.real(np.exp(1j * np.pi / 4.0) * forward_val)

    assert np.isclose(scattered_power, extinction, rtol=1e-10)


@pytest.mark.parametrize("bc", ["soft", "hard"])
def test_reciprocity_principle(bc: str) -> None:
    """Verify Colton & Kress reciprocity: u_inf(x_hat; d) = u_inf(-d; -x_hat)."""
    k, radius = 6.5, 0.75
    obs_deg = 73.0
    inc_deg = 19.0

    lhs = circle_far_field(np.array([np.deg2rad(obs_deg)]), k, radius, angle_deg=inc_deg, bc=bc)[0]
    rhs = circle_far_field(
        np.array([np.deg2rad(inc_deg + 180.0)]), k, radius, angle_deg=obs_deg + 180.0, bc=bc
    )[0]
    assert np.isclose(lhs, rhs, atol=1e-12)
