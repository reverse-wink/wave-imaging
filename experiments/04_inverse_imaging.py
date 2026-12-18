from pathlib import Path
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from wave_imaging.forward.tissue import make_tissue_phantom
from wave_imaging.grid import make_grid, sensor_ring
from wave_imaging.inverse.reconstruction import (
    build_scattering_operator,
    collect_multistatic_data,
    reconstruct_born,
    reconstruct_born_iterative,
)
from wave_imaging.inverse.regularization import (
    add_relative_noise,
    morozov_alpha,
    tikhonov_solve,
)


def main() -> None:
    out_dir = Path("outputs")
    out_dir.mkdir(exist_ok=True)

    k = 4.5
    inc_angles = np.linspace(0.0, 360.0, 16, endpoint=False)
    sx, sy, _ = sensor_ring(radius=2.4, n_sensors=32)

    # 1. Generate synthetic ultrasound data on FINER grid (no inverse crime)
    data_grid = make_grid(limit=1.2, n_points=35)
    phantom_fine = make_tissue_phantom(data_grid)
    clean_data = collect_multistatic_data(data_grid, phantom_fine, k, inc_angles, sx, sy, mode="exact")
    noisy_data = add_relative_noise(clean_data, noise_level=0.02, seed=42)
    noise_norm = float(np.linalg.norm(noisy_data - clean_data))

    # 2. Reconstruct on COARSER inversion grid
    inv_grid = make_grid(limit=1.2, n_points=25)
    phantom_inv = make_tissue_phantom(inv_grid)

    A = build_scattering_operator(inv_grid, k, inc_angles, sx, sy)
    A_real = np.vstack([A.real, A.imag])
    b_real = np.concatenate([noisy_data.ravel().real, noisy_data.ravel().imag])

    alpha_morozov = morozov_alpha(A_real, b_real, noise_norm=noise_norm, tau=1.05)
    m_unreg = reconstruct_born(inv_grid, noisy_data, k, inc_angles, sx, sy, alpha=1e-10)
    m_born = reconstruct_born(inv_grid, noisy_data, k, inc_angles, sx, sy, alpha=alpha_morozov)
    m_bim, misfits = reconstruct_born_iterative(
        inv_grid, noisy_data, k, inc_angles, sx, sy, alpha=max(alpha_morozov, 2e-2), n_iters=4
    )

    # Figure 1: 2x2 Biological Tissue Reconstruction Comparison
    fig, axes = plt.subplots(2, 2, figsize=(11, 9.5))
    panels = [
        (axes[0, 0], data_grid, phantom_fine, "Ground-Truth Tissue (35x35 Fine Grid)", -0.2, 0.7),
        (axes[0, 1], inv_grid, m_unreg, "Unregularized Inversion (2% Noise Blow-Up!)", None, None),
        (
            axes[1, 0],
            inv_grid,
            m_born,
            f"1-Step Born + Tikhonov (alpha={alpha_morozov:.2e})",
            -0.2,
            0.7,
        ),
        (
            axes[1, 1],
            inv_grid,
            m_bim,
            f"Born Iterative Method (4 Iters, Misfit={misfits[-1]:.3f})",
            -0.2,
            0.7,
        ),
    ]

    for ax, g, img, title, vmin, vmax in panels:
        im = ax.pcolormesh(g.X, g.Y, img, shading="auto", cmap="inferno", vmin=vmin, vmax=vmax)
        ax.set_title(title)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_aspect("equal")
        fig.colorbar(im, ax=ax, fraction=0.046)

    plt.tight_layout()
    plt.savefig(out_dir / "04_tissue_reconstruction.png", dpi=150)
    plt.close(fig)

    # Figure 2: Ill-Posedness Diagnostics (Singular Values + Error vs Alpha)
    singular_values = np.linalg.svd(A_real, compute_uv=False)
    alphas = np.geomspace(1e-7, 1e1, 30)
    rel_errors = []
    gt_norm = float(np.linalg.norm(phantom_inv))
    for a in alphas:
        est = tikhonov_solve(A_real, b_real, alpha=float(a)).reshape(inv_grid.X.shape)
        rel_errors.append(float(np.linalg.norm(est - phantom_inv) / gt_norm))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))

    ax1.semilogy(singular_values, lw=2, color="navy")
    ax1.set_title("Born Operator Singular Values (Severe Ill-Posedness)")
    ax1.set_xlabel("Mode Index i")
    ax1.set_ylabel("Singular Value sigma_i")
    ax1.grid(alpha=0.3)

    ax2.loglog(alphas, rel_errors, "o-", lw=2, color="crimson", label="Relative L2 Error")
    ax2.axvline(alpha_morozov, color="seagreen", ls="--", lw=2, label=f"Morozov alpha={alpha_morozov:.2e}")
    ax2.set_title("Bias-Variance Tradeoff: Error vs Regularization alpha")
    ax2.set_xlabel("Tikhonov Parameter alpha")
    ax2.set_ylabel("||m_est - m_true|| / ||m_true||")
    ax2.grid(alpha=0.3, which="both")
    ax2.legend()

    plt.tight_layout()
    plt.savefig(out_dir / "04_ill_posedness_svd.png", dpi=150)
    plt.close(fig)

    print(f"Morozov alpha: {alpha_morozov:.3e}")
    print(f"BIM relative data misfit per iteration: {[round(m, 4) for m in misfits]}")
    print("Saved outputs/04_tissue_reconstruction.png and outputs/04_ill_posedness_svd.png")


if __name__ == "__main__":
    main()