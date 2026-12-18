from __future__ import annotations

import csv
import json
from pathlib import Path
import numpy as np

from wave_imaging.inverse.ugp_diagnostics import (
    relative_l2_error,
    select_alpha_l_curve,
    select_alpha_morozov,
    solve_irls_tv_proxy,
    solve_tikhonov_complex,
    support_iou,
)
from experiments.benchmarks.ugp_ablation import make_synthetic_operator


def main() -> None:
    op, truth = make_synthetic_operator(n_sensors=32, n_pixels=256)
    clean = op @ truth.astype(np.complex128)
    op_scale = float(np.linalg.norm(op, ord=2) ** 2)

    # Multi-noise IRLS alpha sweep + comparison against Morozov & L-curve
    noise_levels = [0.005, 0.02, 0.05]
    irls_grid = op_scale * np.logspace(-9, -2, 24)
    tikh_grid = op_scale * np.logspace(-9, -1, 40)

    sweep_rows: list[dict[str, object]] = []
    best_per_noise: list[dict[str, object]] = []

    for snr_frac in noise_levels:
        rng = np.random.default_rng(int(snr_frac * 10000) + 101)
        noise = rng.standard_normal(clean.shape) + 1j * rng.standard_normal(clean.shape)
        noise = noise / max(float(np.linalg.norm(noise)), 1e-12) * (snr_frac * float(np.linalg.norm(clean)))
        noisy = clean + noise
        noise_norm = float(np.linalg.norm(noise))

        mor = select_alpha_morozov(op, noisy, tikh_grid, noise_norm=noise_norm)
        lcur = select_alpha_l_curve(op, noisy, tikh_grid)
        m_mor = solve_tikhonov_complex(op, noisy, mor.alpha)
        m_lcur = solve_tikhonov_complex(op, noisy, lcur.alpha)

        best_irls = None
        for alpha in irls_grid:
            est = solve_irls_tv_proxy(op, noisy, alpha=float(alpha), n_iters=6)
            row = {
                "noise_frac": snr_frac,
                "alpha": float(alpha),
                "rel_l2": relative_l2_error(est.real, truth),
                "iou": support_iou(est.real, truth),
                "misfit": float(np.linalg.norm(op @ est - noisy)),
            }
            sweep_rows.append(row)
            if best_irls is None or float(row["rel_l2"]) < float(best_irls["rel_l2"]):
                best_irls = row

        best_per_noise.append({
            "noise_frac": snr_frac,
            "morozov_alpha": mor.alpha,
            "morozov_rel_l2": relative_l2_error(m_mor.real, truth),
            "l_curve_alpha": lcur.alpha,
            "l_curve_rel_l2": relative_l2_error(m_lcur.real, truth),
            "best_irls_alpha": best_irls["alpha"],
            "best_irls_rel_l2": best_irls["rel_l2"],
            "best_irls_iou": best_irls["iou"],
        })

    out_dir = Path("reports/ugp")
    with (out_dir / "irls_multinoise_sweep.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(sweep_rows[0].keys()))
        writer.writeheader()
        writer.writerows(sweep_rows)

    (out_dir / "irls_multinoise_best.json").write_text(json.dumps(best_per_noise, indent=2), encoding="utf-8")
    print(json.dumps(best_per_noise, indent=2))


if __name__ == "__main__":
    main()
