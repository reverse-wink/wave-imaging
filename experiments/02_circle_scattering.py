from pathlib import Path
import matplotlib

matplotlib.use("Agg")

import matplotlib.animation as animation
import matplotlib.pyplot as plt
import numpy as np
from wave_imaging.forward.circle import circle_far_field, scatter_circle
from wave_imaging.grid import make_grid
from wave_imaging.waves import snapshot


def main() -> None:
    out_dir = Path("outputs")
    out_dir.mkdir(exist_ok=True)
    radius = 0.7

    # 1. Static 3-panel comparison: Low-k diffraction vs High-k shadow vs Polar far-field
    grid = make_grid(limit=3.0, n_points=301)
    low = scatter_circle(grid, k=3.0, radius=radius, angle_deg=0.0, bc="soft")
    high = scatter_circle(grid, k=12.0, radius=radius, angle_deg=0.0, bc="soft")

    fig = plt.figure(figsize=(15, 4.5))
    ax1 = fig.add_subplot(1, 3, 1)
    ax2 = fig.add_subplot(1, 3, 2)
    ax3 = fig.add_subplot(1, 3, 3, projection="polar")

    for ax, res, title in [
        (ax1, low, "Low Frequency (k = 3): Strong Diffraction"),
        (ax2, high, "High Frequency (k = 12): Shadow + Reflections"),
    ]:
        data = np.ma.masked_where(res.inside_mask, snapshot(res.u_total))
        im = ax.pcolormesh(grid.X, grid.Y, data, shading="auto", cmap="RdBu_r", vmin=-1.5, vmax=1.5)
        ax.add_patch(plt.Circle((0, 0), radius, color="black", zorder=5))
        ax.set_title(title)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_aspect("equal")
        fig.colorbar(im, ax=ax, fraction=0.046)

    angles = np.linspace(0.0, 2.0 * np.pi, 360)
    ff_soft = np.abs(circle_far_field(angles, k=8.0, radius=radius, angle_deg=0.0, bc="soft"))
    ff_hard = np.abs(circle_far_field(angles, k=8.0, radius=radius, angle_deg=0.0, bc="hard"))
    ax3.plot(angles, ff_soft, label="Sound-Soft (Dirichlet)", lw=2)
    ax3.plot(angles, ff_hard, label="Sound-Hard (Neumann)", lw=2, ls="--")
    ax3.set_title("Far-Field Pattern |u_inf(theta)| (k = 8)")
    ax3.legend(loc="upper right", bbox_to_anchor=(1.25, 1.1), fontsize=8)

    plt.tight_layout()
    plt.savefig(out_dir / "02_circle_scattering.png", dpi=150)
    plt.close(fig)

    # 2. Animated GIF: Total wave vs Pure scattered echo
    anim_grid = make_grid(limit=3.0, n_points=181)
    res = scatter_circle(anim_grid, k=8.0, radius=radius, angle_deg=0.0, bc="soft")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.4))
    tot_data = np.ma.masked_where(res.inside_mask, snapshot(res.u_total))
    scat_data = np.ma.masked_where(res.inside_mask, snapshot(res.u_scattered))

    im1 = ax1.pcolormesh(anim_grid.X, anim_grid.Y, tot_data, shading="auto", cmap="RdBu_r", vmin=-1.5, vmax=1.5)
    ax1.add_patch(plt.Circle((0, 0), radius, color="black", zorder=5))
    ax1.set_title("Total Wave u = u_i + u_s (k = 8)")
    ax1.set_aspect("equal")

    im2 = ax2.pcolormesh(anim_grid.X, anim_grid.Y, scat_data, shading="auto", cmap="RdBu_r", vmin=-1.0, vmax=1.0)
    ax2.add_patch(plt.Circle((0, 0), radius, color="black", zorder=5))
    ax2.set_title("Pure Scattered Echo u_s")
    ax2.set_aspect("equal")
    plt.tight_layout()

    phases = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)

    def update(frame: int):
        p = phases[frame]
        im1.set_array(np.ma.masked_where(res.inside_mask, snapshot(res.u_total, phase=p)))
        im2.set_array(np.ma.masked_where(res.inside_mask, snapshot(res.u_scattered, phase=p)))
        return im1, im2

    ani = animation.FuncAnimation(fig, update, frames=len(phases), interval=60, blit=False)
    ani.save(out_dir / "02_circle_diffraction.gif", writer="pillow", fps=16)
    plt.close(fig)
    print("Saved outputs/02_circle_scattering.png and outputs/02_circle_diffraction.gif")


if __name__ == "__main__":
    main()