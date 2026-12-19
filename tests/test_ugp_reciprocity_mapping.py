import numpy as np
from wave_imaging.inverse.ugp_diagnostics import reciprocity_residual, reciprocity_residual_angular


def test_reciprocity_angular_matches_symmetric_matrix() -> None:
    angles = np.linspace(0.0, 2.0 * np.pi, 8, endpoint=False)
    mat = np.outer(np.exp(1j * angles), np.exp(1j * angles))
    mat = mat + mat.T
    assert reciprocity_residual(mat) < 1e-14
    assert reciprocity_residual_angular(mat, angles, phase_shift_rad=0.0) < 1e-14


def test_reciprocity_angular_detects_asymmetry() -> None:
    angles = np.linspace(0.0, 2.0 * np.pi, 8, endpoint=False)
    mat = np.arange(64, dtype=np.complex128).reshape(8, 8)
    assert reciprocity_residual_angular(mat, angles, phase_shift_rad=0.0) > 0.1
