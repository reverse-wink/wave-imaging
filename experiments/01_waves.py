from pathlib import Path
import matplotlib

matplotlib.use("Agg")

import matplotlib.animation as animation
import matplotlib.pyplot as plt
import numpy as np
from wave_imaging.grid import make_grid
from wave_imaging.waves import plane_wave, point_source, snapshot


def main() -> None:
    out_dir = Path("outputs")
    out_dir.mkdir(exist_ok=True)

    # 1. Static 3-panel comparison
    grid = make_grid(limit=3.0, n_points=301)
    u_low = plane_wave(grid, k=3.0, angle_deg=0.0)
    u_high = plane_wave(grid, k=12.0, angle_deg=30.0)
    u_src = point_source(grid, k=8.0, source_xy=(-1.0, 0.5))

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    panels = [
        (snapshot(u_low), "Plane Wave (k = 3, 0 deg)", 1.0),
        (snapshot(u_high), "Plane Wave (k = 12, 30 deg)", 1.0),
        (snapshot(u_src), "2D Point Source Phi(x, y) (k = 8)", 0.15),
    ]
    for ax, (data, title, vmax) in zip(axes, panels):
        im = ax.pcolormesh(
            grid.X, grid.Y, data, shading="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax
        )
        ax.set_title(title)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_aspect("equal")
        fig.colorbar(im, ax=ax, fraction=0.046)

    plt.tight_layout()
    plt.savefig(out_dir / "01_wave_comparison.png", dpi=150)
    plt.close(fig)

    # 2. Looping animation GIF
    anim_grid = make_grid(limit=3.0, n_points=181)
    pw = plane_wave(anim_grid, k=6.0, angle_deg=20.0)
    ps = point_source(anim_grid, k=8.0, source_xy=(0.0, 0.0))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4))
    im1 = ax1.pcolormesh(
        anim_grid.X, anim_grid.Y, snapshot(pw), shading="auto", cmap="RdBu_r", vmin=-1, vmax=1
    )
    ax1.set_title("Incident Plane Wave (u_i)")
    ax1.set_aspect("equal")

    im2 = ax2.pcolormesh(
        anim_grid.X, anim_grid.Y, snapshot(ps), shading="auto", cmap="RdBu_r", vmin=-0.15, vmax=0.15
    )
    ax2.set_title("Outgoing Green's Function Phi(x, y)")
    ax2.set_aspect("equal")
    plt.tight_layout()

    phases = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)

    def update(frame: int):
        p = phases[frame]
        im1.set_array(snapshot(pw, phase=p))
        im2.set_array(snapshot(ps, phase=p))
        return im1, im2

    ani = animation.FuncAnimation(fig, update, frames=len(phases), interval=60, blit=False)
    ani.save(out_dir / "01_wave_motion.gif", writer="pillow", fps=16)
    plt.close(fig)
    print("Saved outputs/01_wave_comparison.png and outputs/01_wave_motion.gif")


if __name__ == "__main__":
    main()
