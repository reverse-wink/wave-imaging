from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from experiments.benchmarks.ugp_tissue_tv_benchmark import build_multifreq_born_operator
from wave_imaging.forward.tissue import scattered_at_points, solve_lippmann_schwinger
from wave_imaging.grid import make_grid, sensor_ring
from wave_imaging.inverse.ugp_diagnostics import (
    relative_l2_error,
    solve_tv_chambolle_pock,
    support_iou,
)


def run_aperture_case(label: str, angles_deg: np.ndarray, seed: int = 101) -> dict[str, object]:
    grid = make_grid(limit=1.0, n_points=13)
    truth = np.zeros_like(grid.X, dtype=np.float64)
    truth[grid.R <= 0.45] = 0.20

    obs_x, obs_y, _ = sensor_ring(radius=3.0, n_sensors=16)
    ks = [2.0, 3.0]
    op_mf = build_multifreq_born_operator(grid, ks, angles_deg, obs_x, obs_y)

    clean_blocks = []
    for k in ks:
        per_k = []
        for ang in angles_deg:
            res = solve_lippmann_schwinger(grid, truth, k=k, angle_deg=float(ang))
            per_k.append(scattered_at_points(res, obs_x, obs_y))
        clean_blocks.append(np.vstack(per_k))
    clean = np.vstack(clean_blocks).ravel()

    rng = np.random.default_rng(seed)
    noise = rng.standard_normal(clean.shape) + 1j * rng.standard_normal(clean.shape)
    noise = noise / max(float(np.linalg.norm(noise)), 1e-12) * (0.02 * float(np.linalg.norm(clean)))
    noisy = clean + noise

    m_tv, objs = solve_tv_chambolle_pock(op_mf, noisy, shape=grid.X.shape, tv_weight=5e-4, n_iters=120)
    truth_flat = truth.ravel()
    peak_true = max(float(np.max(np.abs(truth_flat))), 1e-12)

    return {
        "aperture": label,
        "n_angles": int(len(angles_deg)),
        "seed": seed,
        "rel_l2": relative_l2_error(m_tv, truth_flat),
        "iou": support_iou(m_tv, truth_flat),
        "peak_amp_err": abs(float(np.max(np.abs(m_tv))) - peak_true) / peak_true,
        "obj_start": objs[0] if objs else None,
        "obj_end": objs[-1] if objs else None,
    }


def main() -> None:
    results = [
        run_aperture_case("full_360", np.linspace(0.0, 360.0, 8, endpoint=False), seed=101),
        run_aperture_case("limited_180", np.linspace(0.0, 180.0, 5, endpoint=True), seed=101),
    ]
    out = Path("reports/ugp/aperture_tv_check.json")
    out.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
