from pathlib import Path
import numpy as np
from wave_imaging.grid import make_grid, sensor_ring
from experiments.benchmarks.ugp_tissue_tv_benchmark import build_multifreq_born_operator


def test_multifreq_operator_changes_with_k() -> None:
    grid = make_grid(limit=1.0, n_points=9)
    obs_x, obs_y, _ = sensor_ring(radius=3.0, n_sensors=8)
    angles_deg = np.array([0.0, 90.0])

    op_low = build_multifreq_born_operator(grid, [1.5], angles_deg, obs_x, obs_y)
    op_high = build_multifreq_born_operator(grid, [4.5], angles_deg, obs_x, obs_y)
    assert op_low.shape == op_high.shape
    assert np.linalg.norm(op_low - op_high) / np.linalg.norm(op_high) > 0.5
