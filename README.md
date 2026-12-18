# wave-imaging

**A 2D acoustic scattering and inverse-imaging sandbox in Python.**

`wave-imaging` simulates how time-harmonic acoustic waves interact with
hidden objects, models the scattered fields measured by surrounding
sensors, and explores how those measurements can be used to infer the
object that produced them.

The project connects the **forward problem** (predicting the scattered
wave from a known object) with the **inverse problem** (estimating an
unknown object from scattered-wave measurements). It includes reference
solutions for circular obstacles, a numerical model of penetrable
synthetic tissue, and several reconstruction methods.

> **Scope:** This is a research and learning simulator using a
> simplified 2D scalar Helmholtz model and synthetic phantoms. It is not
> a clinical ultrasound system, does not process real patient data, and
> is not intended for medical diagnosis.

------------------------------------------------------------------------

## At a glance

  -----------------------------------------------------------------------
  Area                                Implementation
  ----------------------------------- -----------------------------------
  Wave model                          2D plane waves and the outgoing
                                      Helmholtz Green's function

  Reference scattering                Fourier--Bessel (Mie-series)
                                      solution for circular sound-soft
                                      and sound-hard obstacles

  Tissue forward model                Lippmann--Schwinger volume-integral
                                      formulation with multiple
                                      scattering

  Approximation                       First-order Born approximation

  Inverse imaging                     Tikhonov-regularized Born
                                      reconstruction and a four-iteration
                                      Born Iterative Method (BIM)

  Shape detection                     Colton--Kirsch Linear Sampling
                                      Method (LSM)

  Numerical tools                     Complex Gaussian noise, SVD-based
                                      regularization, Morozov discrepancy
                                      principle

  Validation                          Tests for boundary conditions,
                                      optical theorem, reciprocity,
                                      inverse reconstruction, and
                                      sampling
  -----------------------------------------------------------------------

## The idea

Imagine placing sensors around an unknown object. Each transmitter sends
an acoustic wave into the domain. The object scatters that wave, and the
surrounding sensors record the resulting echoes.

The simulator creates this process synthetically:

``` mermaid
flowchart LR
    A[Define a 2D object / contrast] --> B[Send incident plane waves]
    B --> C[Forward scattering solver]
    C --> D[Scattered fields at sensors]
    D --> E[Add measurement noise]
    E --> F[Inverse reconstruction]
    F --> G[Estimated contrast or shape]
```

The forward and inverse stages are deliberately separate. This makes it
possible to compare approximations, study measurement noise, and
investigate why recovering an object from scattered waves is numerically
difficult.

## What you can explore

### 1. Acoustic waves and sensor geometry

The core utilities create uniform Cartesian grids, circular sensor
arrangements, incident plane waves, and time-harmonic field snapshots.
The 2D outgoing Green's function is

\[
`\Phi`{=tex}(x,y)=`\frac{i}{4}`{=tex}H_0\^{(1)}(k`\lVert `{=tex}x-y`\rVert`{=tex}),
\]

where (k) is the wavenumber and (H_0\^{(1)}) is the Hankel function of
the first kind.

### 2. Exact scattering by a circular obstacle

`forward/circle.py` implements a Fourier--Bessel (Mie-series) solution
for circular obstacles with two idealized boundary conditions:

-   **Sound-soft (Dirichlet):** the total field vanishes on the obstacle
    boundary.
-   **Sound-hard (Neumann):** the normal derivative of the total field
    vanishes on the boundary.

It computes the scattered field and far-field pattern. These circular
solutions provide useful reference cases for checking the numerical wave
model. The test suite checks the boundary conditions, the 2D optical
theorem, and reciprocity.

### 3. Scattering from a synthetic tissue phantom

`forward/tissue.py` models a penetrable inhomogeneous object through its
contrast function:

\[ m(x)=`\left`{=tex}(`\frac{c_0}{c(x)}`{=tex}`\right`{=tex})\^2-1, \]

where (c_0) is the background wave speed and (c(x)) is the local wave
speed represented by the phantom.

The built-in phantom contains three idealized regions:

  Region                           Contrast Interpretation
  ------------------------------ ---------- --------------------------------------
  Elliptical background region        +0.20 Soft-tissue-like region
  Circular inclusion                  +0.65 Higher-contrast inclusion
  Circular inclusion                  −0.15 Lower-contrast, fluid-like inclusion

These are synthetic contrast values chosen for numerical experiments;
they are not measured tissue properties.

The full forward solver discretizes the **Lippmann--Schwinger volume
integral equation** and solves for the internal total field, accounting
for multiple scattering. Its diagonal self-interaction term uses a
Richmond-style cell integration. A first-order **Born approximation** is
also implemented: it replaces the unknown internal total field with the
incident field, giving a linearized model.

### 4. Reconstructing an image from sensor measurements

The inverse experiments generate synthetic multistatic measurements:
multiple incident directions are used, and the scattered field is
sampled at receiver locations around the phantom.

The project explores two reconstruction approaches:

-   **One-step Born reconstruction:** builds a linear scattering
    operator and estimates the contrast using SVD-based Tikhonov
    regularization.
-   **Born Iterative Method (BIM):** repeatedly updates the estimated
    contrast and the internal fields, using the nonlinear
    Lippmann--Schwinger solver to evaluate the current estimate.

The inverse experiment intentionally uses different grids for data
generation and reconstruction (a finer forward grid and a coarser
inversion grid). This avoids the simplest form of the **inverse crime**,
where the same discretization is used to generate and invert the data.

The experiment adds reproducible complex Gaussian noise at a relative
level of 2%. Its setup uses 16 incident directions and 32 receiver
locations. The unregularized result is shown alongside regularized Born
and BIM reconstructions to illustrate noise amplification and the role
of regularization.

### 5. Qualitative shape reconstruction with Linear Sampling

`inverse/sampling.py` implements the **Colton--Kirsch Linear Sampling
Method**. It uses a far-field operator and computes an indicator of the
form

\[ I(z)=`\frac{1}{\lVert g_z\rVert_2}`{=tex}, \]

where (g_z) is obtained from a regularized far-field equation. Large
indicator values suggest locations associated with the scatterer.

The experiment applies LSM to both a shifted sound-soft circular
obstacle and the penetrable tissue phantom, with 2% noise added to the
far-field data. LSM is used here as a **qualitative shape indicator**;
it is not the same as quantitative recovery of the tissue contrast.

## Experiments

The `experiments/` directory contains runnable scripts, numbered in a
suggested learning order.

  ---------------------------------------------------------------------------------------------
  Script                      Demonstration           Generated output
  --------------------------- ----------------------- -----------------------------------------
  `01_waves.py`               Incident waves, wave    See script for output filenames
                              fields, and grid        
                              utilities               

  `02_circle_scattering.py`   Circular-obstacle       See script for output filenames
                              scattering and          
                              diffraction             

  `03_tissue_scattering.py`   Tissue phantom, exact   `outputs/03_tissue_born_vs_exact.png`,
                              vs. Born fields, sensor `outputs/03_tissue_wave.gif`
                              measurements, animation 

  `04_inverse_imaging.py`     Noisy multistatic data, `outputs/04_tissue_reconstruction.png`,
                              Born/BIM                `outputs/04_ill_posedness_svd.png`
                              reconstruction,         
                              ill-posedness           
                              diagnostics             

  `05_linear_sampling.py`     LSM indicators for a    `outputs/05_linear_sampling.png`
                              circle and tissue       
                              phantom                 
  ---------------------------------------------------------------------------------------------

Each script can be run independently after installation. The scripts
create the `outputs/` directory when needed.

## Getting started

### Requirements

-   Python **3.10 or newer**
-   NumPy
-   SciPy
-   Matplotlib
-   Pillow
-   pytest (development/testing only)

### 1. Clone the repository

``` bash
git clone https://github.com/reverse-wink/wave-imaging.git
cd wave-imaging
```

### 2. Create and activate a virtual environment

**Windows PowerShell**

``` powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

**macOS / Linux**

``` bash
python3 -m venv .venv
source .venv/bin/activate
```

### 3. Install the project

Install the package in editable mode, including the test dependency:

``` bash
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
```

### 4. Run the tests

``` bash
pytest -v
```

### 5. Run an experiment

For example, to run the inverse-imaging experiment:

``` bash
python experiments/04_inverse_imaging.py
```

To run all five experiments:

``` bash
python experiments/01_waves.py
python experiments/02_circle_scattering.py
python experiments/03_tissue_scattering.py
python experiments/04_inverse_imaging.py
python experiments/05_linear_sampling.py
```

Generated plots and animations are written to `outputs/`.

## Project structure

``` text
wave-imaging/
├── experiments/
│   ├── 01_waves.py
│   ├── 02_circle_scattering.py
│   ├── 03_tissue_scattering.py
│   ├── 04_inverse_imaging.py
│   └── 05_linear_sampling.py
├── src/
│   └── wave_imaging/
│       ├── __init__.py
│       ├── grid.py
│       ├── waves.py
│       ├── forward/
│       │   ├── circle.py
│       │   └── tissue.py
│       └── inverse/
│           ├── reconstruction.py
│           ├── regularization.py
│           └── sampling.py
├── tests/
│   ├── test_circle.py
│   ├── test_inverse.py
│   ├── test_sampling.py
│   ├── test_tissue.py
│   └── test_waves.py
├── pyproject.toml
└── README.md
```

## Numerical methods at a glance

  -----------------------------------------------------------------------
  Method                  Role                    Key idea
  ----------------------- ----------------------- -----------------------
  Fourier--Bessel / Mie   Reference solution for  Expand the field in
  series                  a circular obstacle     cylindrical harmonics

  Lippmann--Schwinger     Penetrable-object       Solve for the internal
  equation                forward solver          field including
                                                  multiple scattering

  Born approximation      Linearized forward and  Approximate the
                          inverse model           internal field by the
                                                  incident field

  Tikhonov regularization Stabilize inverse       Penalize large
                          estimates               solutions while fitting
                                                  the data

  SVD                     Stable numerical        Filter poorly
                          implementation          determined singular
                                                  modes

  Morozov discrepancy     Select regularization   Match the residual to
  principle               strength                the expected noise
                                                  level

  Born Iterative Method   Iterative contrast      Update the internal
                          reconstruction          field and contrast
                                                  estimate

  Linear Sampling Method  Qualitative shape       Use a far-field
                          detection               operator indicator
  -----------------------------------------------------------------------

## Tests and validation

The `tests/` directory contains mathematical and numerical checks
covering:

-   Plane-wave and Green's-function behavior.
-   Sound-soft and sound-hard boundary conditions for circular
    obstacles.
-   The 2D optical theorem and reciprocity for the circular reference
    solver.
-   Lippmann--Schwinger and Born-model behavior.
-   Tikhonov regularization and Morozov parameter selection.
-   Reconstruction behavior with noisy synthetic measurements and
    different forward/inverse grids.
-   Linear-sampling behavior.

Run the suite locally with `pytest -v`. The README intentionally does
not hard-code a test count or claim a passing result; the command
reports the result for the version and environment you run.

## Model assumptions and limitations

This project is designed to explore the mathematics and numerical
behavior of inverse scattering. Keep the following limitations in mind:

-   **Two-dimensional model:** the implementation solves a 2D problem,
    not a full 3D ultrasound model.
-   **Scalar acoustic field:** it uses a scalar Helmholtz formulation
    rather than a complete elastic-wave or medical-ultrasound model.
-   **Synthetic phantom:** the built-in object is a hand-defined
    contrast map, not an anatomical dataset.
-   **Idealized acquisition:** measurements are simulated numerically;
    real transducer behavior, coupling, attenuation, calibration, and
    hardware effects are not modeled comprehensively.
-   **Inverse problem is ill-posed:** noise, limited measurements,
    discretization, and regularization choices affect reconstruction
    quality.
-   **LSM is qualitative:** its indicator highlights likely scatterer
    regions; it does not directly provide a calibrated material-property
    image.

## Mathematical reference

The implementation is inspired by the inverse-scattering framework in:

-   David Colton and Rainer Kress, *Inverse Acoustic and Electromagnetic
    Scattering Theory*, Applied Mathematical Sciences, Springer.

The project implements selected numerical experiments and methods
inspired by this framework; it is not a reproduction of the entire text.

## Contributing

Issues, bug reports, and suggestions for numerical experiments are
welcome. If you extend the project, please include a small reproducible
experiment or test for the behavior you add.

## License

No license file is currently present in the repository. Until a license
is added, the repository should be treated as **all rights reserved**;
do not assume that reuse, modification, or redistribution is permitted.
