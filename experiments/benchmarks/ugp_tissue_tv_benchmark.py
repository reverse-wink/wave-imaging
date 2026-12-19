from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from wave_imaging.forward.tissue import scattered_at_points, solve_lippmann_schwinger
from wave_imaging.grid import make_grid, sensor_ring
from wave_imaging.inverse.ugp_diagnostics import (
    relative_l2_error,
    select_alpha_morozov,
    solve_tikhonov_complex,
    solve_tv_chambolle_pock,
    support_iou,
)


def build_multifreq_born_operator(
    grid,
    wavenumbers: list[float],
    angles_deg: np.ndarray,
    obs_x: np.ndarray,
    obs_y: np.ndarray,
) -> np.ndarray:
    """Assemble a physically k-dependent single-scattering operator across wavenumbers."""
    from scipy.special import hankel1
    from wave_imaging.waves import plane_wave

    px = grid.X.ravel()
    py = grid.Y.ravel()
    dx = obs_x[:, None] - px[None, :]
    dy = obs_y[:, None] - py[None, :]
    dist = np.maximum(np.hypot(dx, dy), 1e-6)

    blocks = []
    for k in wavenumbers:
        g_obs = (k**2) * (grid.h**2) * (0.25j) * hankel1(0, k * dist)
        for ang in angles_deg:
            u_inc = plane_wave(grid, k=k, angle_deg=float(ang)).ravel()
            blocks.append(g_obs * u_inc[None, :])
    return np.vstack(blocks)


def main() -> None:
    grid = make_grid(limit=1.0, n_points=13)
    truth = np.zeros_like(grid.X, dtype=np.float64)
    truth[grid.R <= 0.45] = 0.20

    obs_x, obs_y, _ = sensor_ring(radius=3.0, n_sensors=16)
    angles_deg = np.linspace(0.0, 360.0, 8, endpoint=False)
    ks = [2.0, 3.0]

    op_mf = build_multifreq_born_operator(grid, ks, angles_deg, obs_x, obs_y)

    # Generate non-inverse-crime-style LS data at k = 3.0 and pair with multi-freq operator
    clean_blocks = []
    for k in ks:
        per_k = []
        for ang in angles_deg:
            res = solve_lippmann_schwinger(grid, truth, k=k, angle_deg=float(ang))
            per_k.append(scattered_at_points(res, obs_x, obs_y))
        clean_blocks.append(np.vstack(per_k))
    clean = np.vstack(clean_blocks).ravel()

    rng = np.random.default_rng(2026)
    noise_frac = 0.02
    noise = rng.standard_normal(clean.shape) + 1j * rng.standard_normal(clean.shape)
    noise = noise / max(float(np.linalg.norm(noise)), 1e-12) * (noise_frac * float(np.linalg.norm(clean)))
    noisy = clean + noise
    noise_norm = float(np.linalg.norm(noise))

    op_scale = float(np.linalg.norm(op_mf, ord=2) ** 2)
    alphas = op_scale * np.logspace(-8, -1, 16)
    mor = select_alpha_morozov(op_mf, noisy, alphas, noise_norm=noise_norm)
    m_tikh = solve_tikhonov_complex(op_mf, noisy, alpha=mor.alpha, method="lstsq")

    m_tv, objs = solve_tv_chambolle_pock(
        op_mf, noisy, shape=grid.X.shape, tv_weight=5e-4, n_iters=120
    )

    truth_flat = truth.ravel()
    peak_true = max(float(np.max(np.abs(truth_flat))), 1e-12)

    summary = {
        "grid_shape": list(grid.X.shape),
        "wavenumbers": ks,
        "noise_frac": noise_frac,
        "morozov_alpha": mor.alpha,
        "morozov_feasible": mor.feasible,
        "tikhonov_lstsq": {
            "rel_l2": relative_l2_error(m_tikh.real, truth_flat),
            "iou": support_iou(m_tikh.real, truth_flat),
            "peak_amp_err": abs(float(np.max(np.abs(m_tikh.real))) - peak_true) / peak_true,
            "misfit": float(np.linalg.norm(op_mf @ m_tikh - noisy)),
        },
        "tv_chambolle_pock": {
            "rel_l2": relative_l2_error(m_tv, truth_flat),
            "iou": support_iou(m_tv, truth_flat),
            "peak_amp_err": abs(float(np.max(np.abs(m_tv))) - peak_true) / peak_true,
            "misfit": float(np.linalg.norm(op_mf @ m_tv - noisy)),
            "obj_start": objs[0] if objs else None,
            "obj_end": objs[-1] if objs else None,
        },
    }

    out = Path("reports/ugp/tissue_tv_benchmark.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
