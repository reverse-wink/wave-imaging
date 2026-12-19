from __future__ import annotations

import json
from pathlib import Path
import time
import numpy as np

from wave_imaging.forward.circle import circle_far_field
from wave_imaging.forward.tissue import (
    scattered_at_points,
    solve_born,
    solve_lippmann_schwinger,
    tissue_far_field,
)
from wave_imaging.grid import make_grid, sensor_ring


def make_disk_contrast(grid, radius: float = 0.5, value: float = 0.2) -> np.ndarray:
    m = np.zeros_like(grid.X, dtype=np.float64)
    m[grid.R <= radius] = value
    return m


def main() -> None:
    k = 3.0
    radius = 0.5
    contrast_val = 0.2
    obs_x, obs_y, obs_angles = sensor_ring(radius=3.5, n_sensors=32)

    rows = []
    for n_pts in [31, 41, 51]:
        grid = make_grid(limit=1.2, n_points=n_pts)
        contrast = make_disk_contrast(grid, radius=radius, value=contrast_val)

        t0 = time.perf_counter()
        ls_res = solve_lippmann_schwinger(grid, contrast, k=k, angle_deg=0.0)
        dt_ls = time.perf_counter() - t0

        born_res = solve_born(grid, contrast, k=k, angle_deg=0.0)
        u_s_ls = scattered_at_points(ls_res, obs_x, obs_y)
        u_s_born = scattered_at_points(born_res, obs_x, obs_y)
        f_ls = tissue_far_field(ls_res, obs_angles)

        # Check multistatic reciprocity on coarse/medium grids via far-field matrix
        angles_small = np.linspace(0.0, 2.0 * np.pi, 8, endpoint=False)
        U = np.zeros((8, 8), dtype=np.complex128)
        for j, ang in enumerate(angles_small):
            r_j = solve_lippmann_schwinger(grid, contrast, k=k, angle_deg=float(np.rad2deg(ang)))
            U[:, j] = tissue_far_field(r_j, angles_small)
        reciprocity_rel = float(np.linalg.norm(U - U.T) / max(np.linalg.norm(U), 1e-15))

        rows.append({
            "n_points": n_pts,
            "h": float(grid.h),
            "kh": float(k * grid.h),
            "active_cells": int(ls_res.src_x.size),
            "solve_time_s": dt_ls,
            "born_vs_ls_rel_l2": float(np.linalg.norm(u_s_born - u_s_ls) / max(np.linalg.norm(u_s_ls), 1e-15)),
            "far_field_norm": float(np.linalg.norm(f_ls)),
            "reciprocity_rel": reciprocity_rel,
        })

    # Also log soft-circle far-field norm at same k, radius for convention comparison
    f_soft = circle_far_field(obs_angles, k=k, radius=radius, angle_deg=0.0, bc="soft")
    summary = {
        "k": k,
        "radius": radius,
        "contrast": contrast_val,
        "soft_circle_far_field_norm": float(np.linalg.norm(f_soft)),
        "refinement_rows": rows,
    }

    out = Path("reports/ugp/tissue_refinement_audit.json")
    out.write_text(json.dumps(summary, indent=2), encoding="utf8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
