from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from wave_imaging.forward.tissue import scattered_at_points, solve_lippmann_schwinger
from wave_imaging.grid import make_grid, sensor_ring


def main() -> None:
    grid = make_grid(limit=1.0, n_points=31)
    obs_x, obs_y, _ = sensor_ring(radius=3.0, n_sensors=24)
    k = 3.0

    m_base = np.zeros_like(grid.X, dtype=np.float64)
    m_base[grid.R <= 0.45] = 0.20

    smooth_env = np.exp(-((grid.R / 0.45) ** 4))
    m_smooth = m_base + 0.05 * smooth_env
    m_sharp_jump = m_base.copy()
    m_sharp_jump[grid.R <= 0.22] = 0.50

    res_base = solve_lippmann_schwinger(grid, m_base, k=k, angle_deg=0.0)
    res_smooth = solve_lippmann_schwinger(grid, m_smooth, k=k, angle_deg=0.0)
    res_sharp = solve_lippmann_schwinger(grid, m_sharp_jump, k=k, angle_deg=0.0)

    u_base = scattered_at_points(res_base, obs_x, obs_y)
    u_smooth = scattered_at_points(res_smooth, obs_x, obs_y)
    u_sharp = scattered_at_points(res_sharp, obs_x, obs_y)

    denom = max(float(np.linalg.norm(u_base)), 1e-15)
    summary = {
        "k": k,
        "smooth_perturbation_rel_diff": float(np.linalg.norm(u_smooth - u_base) / denom),
        "sharp_core_jump_rel_diff": float(np.linalg.norm(u_sharp - u_base) / denom),
        "note": "Proxy sensitivity check; full grad(1/rho) variable-density LS operator is still pending.",
    }

    out = Path("reports/ugp/variable_density_sensitivity.json")
    out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
