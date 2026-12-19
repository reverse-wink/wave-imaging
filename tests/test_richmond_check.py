import numpy as np
from wave_imaging.forward.tissue import _richmond_diagonal


def test_richmond_diagonal_finite_and_refines() -> None:
    k = 6.0
    d_coarse = _richmond_diagonal(k, 0.2)
    d_fine = _richmond_diagonal(k, 0.1)
    assert np.isfinite(d_coarse) and np.isfinite(d_fine)
    assert abs(d_fine) < abs(d_coarse)
