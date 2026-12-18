import numpy as np
from wave_imaging.forward.tissue import (
    make_tissue_phantom,
    scattered_at_points,
    solve_born,
    solve_lippmann_schwinger,
    tissue_far_field,
)
from wave_imaging.grid import make_grid, sensor_ring


def test_zero_contrast_produces_no_scattering() -> None:
    grid = make_grid(limit=1.0, n_points=21)
    sx, sy, _ = sensor_ring(radius=2.5, n_sensors=16)
    res = solve_lippmann_schwinger(grid, np.zeros_like(grid.X), k=5.0)
    u_s = scattered_at_points(res, sx, sy)
    assert np.allclose(u_s, 0.0)


def test_weak_contrast_matches_born_approximation() -> None:
    """When tissue contrast is tiny (1e-3), Born matches full multiple scattering."""
    grid = make_grid(limit=1.0, n_points=25)
    contrast = np.where(grid.R <= 0.6, 1e-3, 0.0)
    sx, sy, _ = sensor_ring(radius=2.5, n_sensors=32)

    u_exact = scattered_at_points(solve_lippmann_schwinger(grid, contrast, k=4.0), sx, sy)
    u_born = scattered_at_points(solve_born(grid, contrast, k=4.0), sx, sy)

    rel_err = np.linalg.norm(u_exact - u_born) / np.linalg.norm(u_exact)
    assert rel_err < 0.02


def test_strong_contrast_breaks_born_approximation() -> None:
    """At biological/strong contrast, multiple scattering makes Born diverge."""
    grid = make_grid(limit=1.2, n_points=29)
    contrast = np.where(grid.R <= 0.7, 0.8, 0.0)
    sx, sy, _ = sensor_ring(radius=2.5, n_sensors=32)

    u_exact = scattered_at_points(solve_lippmann_schwinger(grid, contrast, k=5.0), sx, sy)
    u_born = scattered_at_points(solve_born(grid, contrast, k=5.0), sx, sy)

    rel_err = np.linalg.norm(u_exact - u_born) / np.linalg.norm(u_exact)
    assert rel_err > 0.25


def test_lippmann_schwinger_reciprocity() -> None:
    """Asymmetric biological phantom still obeys reciprocity u_inf(x; d) = u_inf(-d; -x)."""
    grid = make_grid(limit=1.2, n_points=31)
    contrast = make_tissue_phantom(grid)
    k = 5.0
    inc_deg, obs_deg = 22.0, 115.0

    res1 = solve_lippmann_schwinger(grid, contrast, k=k, angle_deg=inc_deg)
    lhs = tissue_far_field(res1, np.array([np.deg2rad(obs_deg)]))[0]

    res2 = solve_lippmann_schwinger(grid, contrast, k=k, angle_deg=obs_deg + 180.0)
    rhs = tissue_far_field(res2, np.array([np.deg2rad(inc_deg + 180.0)]))[0]

    assert np.isclose(lhs, rhs, atol=1e-11)


def test_optical_theorem_conserved_by_ls_but_violated_by_born() -> None:
    """Lossless Lippmann-Schwinger conserves acoustic energy; Born does not."""
    grid = make_grid(limit=1.2, n_points=37)
    contrast = make_tissue_phantom(grid)
    k, angle_deg = 4.5, 30.0
    n_angles = 128
    obs = np.linspace(0.0, 2.0 * np.pi, n_angles, endpoint=False)
    fwd = np.array([np.deg2rad(angle_deg)])

    # Exact Lippmann-Schwinger
    res_ls = solve_lippmann_schwinger(grid, contrast, k=k, angle_deg=angle_deg)
    ff_ls = tissue_far_field(res_ls, obs)
    power_ls = (2.0 * np.pi / n_angles) * np.sum(np.abs(ff_ls) ** 2)
    ext_ls = -np.sqrt(8.0 * np.pi / k) * np.real(
        np.exp(1j * np.pi / 4.0) * tissue_far_field(res_ls, fwd)[0]
    )
    assert np.isclose(power_ls, ext_ls, rtol=2e-2)

    # First-order Born (zero forward extinction despite nonzero scattered energy!)
    res_born = solve_born(grid, contrast, k=k, angle_deg=angle_deg)
    ff_born = tissue_far_field(res_born, obs)
    power_born = (2.0 * np.pi / n_angles) * np.sum(np.abs(ff_born) ** 2)
    ext_born = -np.sqrt(8.0 * np.pi / k) * np.real(
        np.exp(1j * np.pi / 4.0) * tissue_far_field(res_born, fwd)[0]
    )
    assert power_born > 1e-2
    assert abs(ext_born) < 1e-12