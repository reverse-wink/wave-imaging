# wave-imaging

2D acoustic wave scattering simulation and biological image reconstruction in Python, built around the mathematical framework of Colton & Kress (*Inverse Acoustic and Electromagnetic Scattering Theory*).

## What's Inside

- **Core Infrastructure (`src/wave_imaging/`)**
  - `grid.py`: 2D Cartesian/polar grids and circular ultrasound sensor rings.
  - `waves.py`: Frequency-to-wavenumber conversion, incident plane waves, 2D Helmholtz Green's function ($\Phi(x,y) = \frac{i}{4} H_0^{(1)}(k|x-y|)$), and time-harmonic snapshots.
- **Forward Scattering (`src/wave_imaging/forward/`)**
  - `circle.py`: Exact Fourier–Bessel (Mie) solver for sound-soft and sound-hard circular obstacles + far-field patterns, verified against the 2D Optical Theorem and Reciprocity Principle.
  - `tissue.py`: Penetrable biological tissue simulator solving the 2D Lippmann–Schwinger volume integral equation (with exact Richmond self-cell integration) vs. the weak-scattering Born approximation.
- **Inverse Image Reconstruction (`src/wave_imaging/inverse/`)**
  - `regularization.py`: Complex Gaussian noise injection, SVD-based Tikhonov solver, and Morozov's Discrepancy Principle for automatic regularization selection.
  - `reconstruction.py`: Multistatic ultrasound data collection, linearized Born reconstruction, and nonlinear Born Iterative Method (BIM) without inverse crime.
  - `sampling.py`: Colton & Kirsch Linear Sampling Method (LSM) for qualitative shape reconstruction from noisy far-field data without material priors.

## Quick Start

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -e ".[dev]"
pytest -v