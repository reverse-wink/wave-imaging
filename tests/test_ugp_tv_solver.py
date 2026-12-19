import numpy as np
from wave_imaging.inverse.ugp_diagnostics import solve_tv_chambolle_pock


def test_tv_solver_reduces_objective_and_recovers_piecewise_signal() -> None:
    rng = np.random.default_rng(42)
    shape = (8, 8)
    n_pix = 64
    op = rng.standard_normal((40, n_pix)) * 0.25 + 0.02j * rng.standard_normal((40, n_pix))

    truth = np.zeros(shape, dtype=np.float64)
    truth[2:6, 2:6] = 1.0
    data = op @ truth.ravel().astype(np.complex128)

    est, objs = solve_tv_chambolle_pock(op, data, shape=shape, tv_weight=1e-2, n_iters=150)
    assert len(objs) >= 1
    assert np.all(np.isfinite(est))
    assert objs[-1] <= objs[0] * 1.05
    rel_err = float(np.linalg.norm(est - truth.ravel()) / np.linalg.norm(truth.ravel()))
    assert rel_err < 0.75
