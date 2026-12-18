from __future__ import annotations

import csv
import json
from pathlib import Path
import time
import numpy as np

from wave_imaging.inverse.ugp_diagnostics import (
    relative_l2_error,
    select_alpha_l_curve,
    select_alpha_morozov,
    solve_irls_tv_proxy,
    solve_tikhonov_complex,
    support_iou,
)


def make_synthetic_operator(n_sensors: int = 32, n_pixels: int = 256) -> tuple[np.ndarray, np.ndarray]:
    angles = np.linspace(0.0, 2.0 * np.pi, n_sensors, endpoint=False)
    grid_1d = np.linspace(-1.0, 1.0, int(np.sqrt(n_pixels)))
    gx, gy = np.meshgrid(grid_1d, grid_1d)
    pts = np.column_stack([gx.ravel(), gy.ravel()])

    rx = pts[:, 0:1] - 2.2 * np.cos(angles)[None, :]
    ry = pts[:, 1:2] - 2.2 * np.sin(angles)[None, :]
    dist = np.sqrt(rx * rx + ry * ry) + 0.25
    forward_op = (np.exp(1j * 4.5 * dist) / np.sqrt(dist)).T / n_pixels

    truth = np.zeros(pts.shape[0], dtype=np.float64)
    truth[np.linalg.norm(pts - np.array([0.25, 0.20]), axis=1) < 0.35] = 0.65
    truth[np.linalg.norm(pts - np.array([-0.35, -0.25]), axis=1) < 0.22] = -0.25
    return forward_op, truth


def run_frequency_hopping_bim(
    frequencies: list[float],
    base_op: np.ndarray,
    data_noisy: np.ndarray,
    alpha: float,
    iters_per_band: int = 3,
) -> np.ndarray:
    m_est = np.zeros(base_op.shape[1], dtype=np.complex128)
    for f_scale in frequencies:
        op_k = base_op * f_scale
        for _ in range(iters_per_band):
            residual = data_noisy - op_k @ m_est
            delta = solve_tikhonov_complex(op_k, residual, alpha=alpha)
            m_est = m_est + delta
    return m_est


def main() -> None:
    out_dir = Path("reports/ugp")
    out_dir.mkdir(parents=True, exist_ok=True)

    forward_op, truth = make_synthetic_operator(n_sensors=32, n_pixels=256)
    clean_data = forward_op @ truth.astype(np.complex128)
    op_scale = float(np.linalg.norm(forward_op, ord=2) ** 2)
    alphas = op_scale * np.logspace(-9, -1, 40)
    noise_levels = [0.005, 0.02, 0.05]

    rows: list[dict[str, object]] = []
    for snr_frac in noise_levels:
        rng = np.random.default_rng(int(snr_frac * 10000))
        noise = rng.standard_normal(clean_data.shape) + 1j * rng.standard_normal(clean_data.shape)
        noise = noise / max(float(np.linalg.norm(noise)), 1e-12) * (snr_frac * float(np.linalg.norm(clean_data)))
        noisy_data = clean_data + noise
        noise_norm = float(np.linalg.norm(noise))

        t0 = time.perf_counter()
        mor = select_alpha_morozov(forward_op, noisy_data, alphas, noise_norm=noise_norm)
        m_mor = solve_tikhonov_complex(forward_op, noisy_data, mor.alpha)
        dt_mor = time.perf_counter() - t0
        rows.append({
            "noise_frac": snr_frac,
            "method": "tikhonov_morozov",
            "alpha": mor.alpha,
            "rel_l2": relative_l2_error(m_mor.real, truth),
            "iou": support_iou(m_mor.real, truth),
            "misfit": float(np.linalg.norm(forward_op @ m_mor - noisy_data)),
            "runtime_s": dt_mor,
        })

        t0 = time.perf_counter()
        lcur = select_alpha_l_curve(forward_op, noisy_data, alphas)
        m_lcur = solve_tikhonov_complex(forward_op, noisy_data, lcur.alpha)
        dt_lcur = time.perf_counter() - t0
        rows.append({
            "noise_frac": snr_frac,
            "method": "tikhonov_l_curve",
            "alpha": lcur.alpha,
            "rel_l2": relative_l2_error(m_lcur.real, truth),
            "iou": support_iou(m_lcur.real, truth),
            "misfit": float(np.linalg.norm(forward_op @ m_lcur - noisy_data)),
            "runtime_s": dt_lcur,
        })

        alpha_tv = min(mor.alpha, lcur.alpha)
        t0 = time.perf_counter()
        m_tv = solve_irls_tv_proxy(forward_op, noisy_data, alpha=alpha_tv, n_iters=6)
        dt_tv = time.perf_counter() - t0
        rows.append({
            "noise_frac": snr_frac,
            "method": "irls_tv_proxy",
            "alpha": alpha_tv,
            "rel_l2": relative_l2_error(m_tv.real, truth),
            "iou": support_iou(m_tv.real, truth),
            "misfit": float(np.linalg.norm(forward_op @ m_tv - noisy_data)),
            "runtime_s": dt_tv,
        })

        alpha_fh = mor.alpha
        t0 = time.perf_counter()
        m_fh = run_frequency_hopping_bim([0.6, 0.85, 1.0], forward_op, noisy_data, alpha=alpha_fh)
        dt_fh = time.perf_counter() - t0
        rows.append({
            "noise_frac": snr_frac,
            "method": "freq_hopping_bim",
            "alpha": alpha_fh,
            "rel_l2": relative_l2_error(m_fh.real, truth),
            "iou": support_iou(m_fh.real, truth),
            "misfit": float(np.linalg.norm(forward_op @ m_fh - noisy_data)),
            "runtime_s": dt_fh,
        })

    csv_path = out_dir / "ablation_summary.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    (out_dir / "ablation_summary.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print(f"Wrote {len(rows)} benchmark rows to {csv_path}")


if __name__ == "__main__":
    main()
