from pathlib import Path
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from wave_imaging.forward.tissue import make_tissue_phantom
from wave_imaging.grid import make_grid
from wave_imaging.inverse.regularization import add_relative_noise
from wave_imaging.inverse.sampling import (
    circle_far_field_matrix,
    linear_sampling_map,
    tissue_far_field_matrix,
)


def main() -> None:
    out_dir = Path("outputs")
    out_dir.mkdir(exist_ok=True)

    vis_grid = make_grid(limit=2.0, n_points=101)

    # 1. Shifted Sound-Soft Obstacle (k = 6, 2% noise)
    cx, cy, radius = 0.40, -0.30, 0.75
    U_circ, ang_circ = circle_far_field_matrix(
        k=6.0, radius=radius, center=(cx, cy), n_angles=48, bc="soft"
    )
    ind_circ = linear_sampling_map(
        vis_grid, add_relative_noise(U_circ, 0.02, seed=42), ang_circ, k=6.0
    )

    # 2. Asymmetric Penetrable Biological Tissue Phantom (k = 5, 2% noise)
    data_grid = make_grid(limit=1.2, n_points=31)
    contrast = make_tissue_phantom(data_grid)
    U_tis, ang_tis = tissue_far_field_matrix(data_grid, contrast, k=5.0, n_angles=36)
    ind_tis = linear_sampling_map(
        vis_grid, add_relative_noise(U_tis, 0.02, seed=7), ang_tis, k=5.0
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.2))

    im1 = ax1.pcolormesh(
        vis_grid.X, vis_grid.Y, ind_circ / np.max(ind_circ), shading="auto", cmap="magma"
    )
    ax1.add_patch(
        plt.Circle((cx, cy), radius, fill=False, edgecolor="cyan", ls="--", lw=2, label="True Obstacle")
    )
    ax1.set_title("Linear Sampling Method: Shifted Obstacle (2% Noise)")
    ax1.set_xlabel("x")
    ax1.set_ylabel("y")
    ax1.set_aspect("equal")
    ax1.legend(loc="upper left")
    fig.colorbar(im1, ax=ax1, fraction=0.046, label="Normalized 1 / ||g_z||")

    im2 = ax2.pcolormesh(
        vis_grid.X, vis_grid.Y, ind_tis / np.max(ind_tis), shading="auto", cmap="magma"
    )
    ax2.contour(
        data_grid.X,
        data_grid.Y,
        contrast,
        levels=[0.1, 0.4],
        colors=["cyan", "lime"],
        linestyles="--",
        linewidths=1.8,
    )
    ax2.set_title("Linear Sampling Method: Tissue Phantom (2% Noise)")
    ax2.set_xlabel("x")
    ax2.set_ylabel("y")
    ax2.set_aspect("equal")
    fig.colorbar(im2, ax=ax2, fraction=0.046, label="Normalized 1 / ||g_z||")

    plt.tight_layout()
    plt.savefig(out_dir / "05_linear_sampling.png", dpi=150)
    plt.close(fig)
    print("Saved outputs/05_linear_sampling.png")


if __name__ == "__main__":
    main()