from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from wave_imaging.inverse.ugp_diagnostics import (
    relative_l2_error,
    solve_irls_tv_proxy,
    support_iou,
)
from experiments.benchmarks.ugp_ablation import make_synthetic_operator


def main() -> None:
    op, truth = make_synthetic_operator(n_sensors=32, n_pixels=256)
    clean = op @ truth.astype(np.complex128)
    rng = np.random.default_rng(2026)
    noise_frac = 0.02
    noise = rng.standard_normal(clean.shape) + 1j * rng.standard_normal(clean.shape)
    noise = noise / max(float(np.linalg.norm(noise)), 1e-12) * (noise_frac * float(np.linalg.norm(clean)))
    noisy = clean + noise

    op_scale = float(np.linalg.norm(op, ord=2) ** 2)
    grid = op_scale * np.logspace(-10, -2, 25)

    best = None
    for alpha in grid:
        est = solve_irls_tv_proxy(op, noisy, alpha=float(alpha), n_iters=6)
        err = relative_l2_error(est.real, truth)
        iou = support_iou(est.real, truth)
        misfit = float(np.linalg.norm(op @ est - noisy))
        record = {"alpha": float(alpha), "rel_l2": err, "iou": iou, "misfit": misfit}
        if best is None or record["rel_l2"] < best["rel_l2"]:
            best = record

    out = Path("reports/ugp/irls_alpha_sweep.json")
    out.write_text(json.dumps(best, indent=2), encoding="utf-8")
    print("Best IRLS @ 0.02 noise:", best)


if __name__ == "__main__":
    main()
