from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from wave_imaging.forward.tissue import scattered_at_points, solve_lippmann_schwinger
from wave_imaging.grid import make_grid, sensor_ring


def main() -> None:
    grid = make_grid(limit=1.0, n_points=31)
    obs_x, obs_y, _ = sensor_ring(radius=3.0, n_sensors=24)
    contrast = np.zeros_like(grid.X, dtype=np.float64)
    contrast[grid.R <= 0.45] = 0.20

    k_lossless = 3.0 + 0.0j
    k_attenuated = 3.0 + 0.15j

    res_0 = solve_lippmann_schwinger(grid, contrast, k=k_lossless, angle_deg=0.0)
    res_att = solve_lippmann_schwinger(grid, contrast, k=k_attenuated, angle_deg=0.0)

    u_0 = scattered_at_points(res_0, obs_x, obs_y)
    u_att = scattered_at_points(res_att, obs_x, obs_y)

    summary = {
        "k_lossless": [float(k_lossless.real), float(k_lossless.imag)],
        "k_attenuated": [float(k_attenuated.real), float(k_attenuated.imag)],
        "lossless_norm": float(np.linalg.norm(u_0)),
        "attenuated_norm": float(np.linalg.norm(u_att)),
        "rel_diff": float(np.linalg.norm(u_att - u_0) / max(np.linalg.norm(u_0), 1e-15)),
    }

    out = Path("reports/ugp/attenuation_check.json")
    out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
