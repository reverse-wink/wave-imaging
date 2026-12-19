from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.special import h1vp, hankel1, jv, jvp

from wave_imaging.forward.tissue import solve_lippmann_schwinger, tissue_far_field
from wave_imaging.grid import make_grid


def exact_penetrable_circle_far_field(
    obs_angles: np.ndarray,
    k: float,
    radius: float,
    contrast: float,
    angle_deg: float = 0.0,
) -> np.ndarray:
    """Exact 2D Fourier-Bessel far-field pattern for a penetrable cylinder (e^{-i omega t}).

    Inside r < a: wavenumber k_in = k * sqrt(1 + m).
    Boundary conditions at r = a: continuity of u and du/dr.
    """
    k_in = k * np.sqrt(1.0 + contrast)
    ka = k * radius
    kin_a = k_in * radius
    n_max = int(max(18, np.ceil(max(ka, abs(kin_a)) + 4.0 * max(ka, abs(kin_a)) ** (1.0 / 3.0) + 12.0)))

    alpha = np.deg2rad(angle_deg)
    phi = obs_angles - alpha
    prefactor = np.sqrt(2.0 / (np.pi * k)) * np.exp(-1j * np.pi / 4.0)

    total = np.zeros_like(obs_angles, dtype=np.complex128)
    for n in range(n_max + 1):
        jn_in = jv(n, kin_a)
        jp_in = jvp(n, kin_a)
        jn_out = jv(n, ka)
        jp_out = jvp(n, ka)
        hn_out = hankel1(n, ka)
        hp_out = h1vp(n, ka)

        # Solve [H_n(ka), -J_n(k_in a); k H_n'(ka), -k_in J_n'(k_in a)] [a_n; b_n] = -(i^n) [J_n(ka); k J_n'(ka)]
        num = k * jp_out * jn_in - k_in * jn_out * jp_in
        den = k_in * hn_out * jp_in - k * hp_out * jn_in
        a_n = (1j ** n) * (num / den)

        weight = 1.0 if n == 0 else 2.0
        total += weight * ((-1j) ** n) * a_n * np.cos(n * phi)

    return prefactor * total


def main() -> None:
    k = 3.0
    radius = 0.5
    contrast_val = 0.2
    obs_angles = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)
    f_exact = exact_penetrable_circle_far_field(obs_angles, k=k, radius=radius, contrast=contrast_val)

    rows = []
    for n_pts in [31, 41, 51, 61]:
        grid = make_grid(limit=1.0, n_points=n_pts)
        contrast = np.zeros_like(grid.X, dtype=np.float64)
        contrast[grid.R <= radius] = contrast_val

        res = solve_lippmann_schwinger(grid, contrast, k=k, angle_deg=0.0)
        f_ls = tissue_far_field(res, obs_angles)
        rel_err = float(np.linalg.norm(f_ls - f_exact) / max(np.linalg.norm(f_exact), 1e-15))
        rows.append({
            "n_points": n_pts,
            "h": float(grid.h),
            "active_cells": int(res.src_x.size),
            "ls_norm": float(np.linalg.norm(f_ls)),
            "exact_norm": float(np.linalg.norm(f_exact)),
            "rel_far_field_err": rel_err,
        })

    out = Path("reports/ugp/penetrable_circle_exact_check.json")
    out.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
