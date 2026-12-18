from pathlib import Path
import matplotlib

matplotlib.use("Agg")

import matplotlib.animation as animation
import matplotlib.pyplot as plt
import numpy as np
from wave_imaging.forward.tissue import (
    make_tissue_phantom,
    scattered_at_points,
    solve_born,
    solve_lippmann_schwinger,
)
from wave_imaging.grid import make_grid, sensor_ring
from wave_imaging.waves import plane_wave, snapshot


def main() -> None:
    out_dir = Path("outputs")
    out_dir.mkdir(exist_ok=True)

    k = 6.0
    angle_deg = 0.0

    # Solve on compact tissue grid (~450 active pixels -> fast & accurate)
    tissue_grid = make_grid(limit=1.2, n_points=45)
    contrast = make_tissue_phantom(tissue_grid)

    res_ls = solve_lippmann_schwinger(tissue_grid, contrast, k=k, angle_deg=angle_deg)
    res_born = solve_born(tissue_grid, contrast, k=k, angle_deg=angle_deg)

    # Evaluate on wider visualization grid
    vis_grid = make_grid(limit=2.8, n_points=121)
    u_inc = plane_wave(vis_grid, k=k, angle_deg=angle_deg)
    u_tot_ls = u_inc + scattered_at_points(res_ls, vis_grid.X, vis_grid.Y)
    u_tot_born = u_inc + scattered_at_points(res_born, vis_grid.X, vis_grid.Y)

    # Sensor ring measurements
    sx, sy, angles = sensor_ring(radius=2.4, n_sensors=64)
    meas_ls = scattered_at_points(res_ls, sx, sy)
    meas_born = scattered_at_points(res_born, sx, sy)

    # 1. Static 2x2 diagnostic figure
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.5))

    im0 = axes[0, 0].pcolormesh(
        tissue_grid.X, tissue_grid.Y, contrast, shading="auto", cmap="inferno", vmin=-0.2, vmax=0.7
    )
    axes[0, 0].scatter(sx, sy, s=12, c="cyan", edgecolors="black", linewidths=0.4, label="64 Sensors")
    axes[0, 0].set_xlim(-2.8, 2.8)
    axes[0, 0].set_ylim(-2.8, 2.8)
    axes[0, 0].set_title("Biological Phantom Contrast m(x) + Sensor Ring")
    axes[0, 0].set_aspect("equal")
    axes[0, 0].legend(loc="upper right", fontsize=8)
    fig.colorbar(im0, ax=axes[0, 0], fraction=0.046)

    for ax, field, title in [
        (axes[0, 1], u_tot_ls, "Exact Lippmann-Schwinger Total Field (k = 6)"),
        (axes[1, 0], u_tot_born, "Weak-Scattering Born Approximation (k = 6)"),
    ]:
        im = ax.pcolormesh(
            vis_grid.X, vis_grid.Y, snapshot(field), shading="auto", cmap="RdBu_r", vmin=-1.6, vmax=1.6
        )
        ax.contour(tissue_grid.X, tissue_grid.Y, np.abs(contrast) > 0.05, levels=[0.5], colors="black", linewidths=1.0)
        ax.set_title(title)
        ax.set_aspect("equal")
        fig.colorbar(im, ax=ax, fraction=0.046)

    deg = np.rad2deg(angles)
    axes[1, 1].plot(deg, np.abs(meas_ls), lw=2.2, label="Exact Lippmann-Schwinger")
    axes[1, 1].plot(deg, np.abs(meas_born), lw=2.0, ls="--", label="Born Approximation")
    axes[1, 1].set_title("Scattered Wave Amplitude at 64 Sensors")
    axes[1, 1].set_xlabel("Sensor Angle (deg)")
    axes[1, 1].set_ylabel("|u_s|")
    axes[1, 1].grid(alpha=0.3)
    axes[1, 1].legend()

    plt.tight_layout()
    plt.savefig(out_dir / "03_tissue_born_vs_exact.png", dpi=150)
    plt.close(fig)

    # 2. Animated GIF of sound passing & refracting through soft tissue
    fig, ax = plt.subplots(figsize=(5.5, 5.2))
    im = ax.pcolormesh(
        vis_grid.X, vis_grid.Y, snapshot(u_tot_ls), shading="auto", cmap="RdBu_r", vmin=-1.6, vmax=1.6
    )
    ax.contour(tissue_grid.X, tissue_grid.Y, contrast, levels=[0.1, 0.4], colors=["black", "yellow"], linewidths=1.2)
    ax.set_title("Acoustic Wave Refracting Through Tissue (k = 6)")
    ax.set_aspect("equal")
    plt.tight_layout()

    phases = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)

    def update(frame: int):
        im.set_array(snapshot(u_tot_ls, phase=phases[frame]))
        return (im,)

    ani = animation.FuncAnimation(fig, update, frames=len(phases), interval=60, blit=False)
    ani.save(out_dir / "03_tissue_wave.gif", writer="pillow", fps=16)
    plt.close(fig)
    print("Saved outputs/03_tissue_born_vs_exact.png and outputs/03_tissue_wave.gif")


if __name__ == "__main__":
    main()