# 2D Wave-Imaging Mathematical Contract

This document defines the exact mathematical conventions, sign choices, and assumptions used across `src/wave_imaging/`. Keeping everything locked in one place prevents sign mismatches, unit confusion, and hidden bugs between the forward and inverse solvers.

> **Why this matters:** In wave imaging, a single flipped sign (for example, `exp(-iωt)` vs. `exp(+iωt)`) reverses outgoing and incoming waves. This contract keeps every module aligned.

---

## Quick Reference

| Quantity | Symbol / Formula | Code Reference |
| :--- | :--- | :--- |
| Acoustic field | $u(\mathbf{x})$ | Scalar pressure / potential proxy |
| Time convention | $e^{-i\omega t}$ | `snapshot(field, phase)` in `src/wave_imaging/waves.py` |
| Wavenumber | $k = \omega / c_0 = 2\pi f / c_0$ | `wavenumber(frequency_hz, sound_speed=1540.0)` |
| Contrast | $m(\mathbf{x}) = (c_0 / c(\mathbf{x}))^2 - 1$ | Constant-density Helmholtz contrast |
| Incident plane wave | $u^{\mathrm{inc}}(\mathbf{x}; \hat{\mathbf{d}}) = e^{i k \hat{\mathbf{d}} \cdot \mathbf{x}}$ | $\hat{\mathbf{d}} = (\cos\theta, \sin\theta)$ |
| 2D Green's function | $\Phi(\mathbf{x}, \mathbf{y}) = \frac{i}{4} H_0^{(1)}(k \lvert \mathbf{x} - \mathbf{y} \rvert)$ | Guarded with `eps = 1e-6` where noted |
| Scattered field | $u^{\mathrm{sc}} = u - u^{\mathrm{inc}}$ | Total minus incident field |
| Measurement model | $d = \mathcal{F}(m) + \eta$ | Forward map plus noise $\eta$ |

---

## 1. Physical Setup & Time Convention

1. **Physical field:** We model a time-harmonic, 2D scalar acoustic wavefield $u(\mathbf{x})$, used as a proxy for acoustic pressure or velocity potential.
2. **Time convention:** All fields assume $e^{-i\omega t}$ time dependence, matching `snapshot(field, phase)` in `src/wave_imaging/waves.py`.
3. **Background medium:** The background is a uniform 2D acoustic fluid with constant sound speed $c_0$ and constant density. (Variable-density modeling with $\nabla(1/\rho)$ terms is deferred to Phase 4.)

---

## 2. Units & Coordinate Regimes

4. **Wavenumber:** Computed as:

   $$k = \frac{\omega}{c_0} = \frac{2\pi f}{c_0}$$

   via `wavenumber(frequency_hz, sound_speed=1540.0)`.

5. **SI vs. normalized coordinates:**
   - `wavenumber()` operates in **SI units** ($\mathrm{Hz}$, $\mathrm{m/s}$, $\mathrm{rad/m}$).
   - The simulation grids (`make_grid`) and benchmark scripts operate in **dimensionless / normalized coordinates**, not calibrated SI tissue scans.

---

## 3. Governing Equations & Scattering Model

6. **Material contrast:** Under constant density, variations in wave speed $c(\mathbf{x})$ are captured by the dimensionless contrast:

   $$m(\mathbf{x}) = \left(\frac{c_0}{c(\mathbf{x})}\right)^2 - 1$$

   - $m(\mathbf{x}) = 0$ means the point matches the background medium ($c = c_0$).
   - $m(\mathbf{x}) > 0$ means waves travel slower than the background ($c < c_0$).

7. **Helmholtz & Lippmann–Schwinger equations:**
   - In homogeneous regions (outside any scatterer):

     $$(\Delta + k^2) u = 0$$

   - On the active support of a penetrable scatterer, the discretised Lippmann–Schwinger volume system is:

     $$\bigl(I - k^2 G\,\mathrm{diag}(m)\bigr) u_{\mathrm{int}} = u_{\mathrm{inc}}$$

8. **Incident field:** A plane wave travelling in direction $\hat{\mathbf{d}} = (\cos\theta, \sin\theta)$ is written as:

   $$u^{\mathrm{inc}}(\mathbf{x}; \hat{\mathbf{d}}) = \exp(i k \hat{\mathbf{d}} \cdot \mathbf{x})$$

9. **Outgoing 2D Green's function:** Under the $e^{-i\omega t}$ convention, the free-space Green's function for $\lvert \mathbf{x} - \mathbf{y} \rvert > 0$ is:

   $$\Phi(\mathbf{x}, \mathbf{y}) = \frac{i}{4} H_0^{(1)}(k \lvert \mathbf{x} - \mathbf{y} \rvert)$$

   where $H_0^{(1)}$ is the order-zero Hankel function of the first kind. Near the singularity, evaluations are guarded with `eps = 1e-6` where noted.

10. **Scattered field:** The total field is split into the known incoming wave and the wave produced by the scatterer:

    $$u^{\mathrm{sc}} = u - u^{\mathrm{inc}}$$

---

## 4. Far-Field, Boundaries & Sensors

11. **Far-field convention:** At large distances, the scattered field behaves according to the asymptotic scattering amplitude $u^{\infty}(\hat{\mathbf{x}})$. *(Verified against the exact Fourier–Bessel penetrable-cylinder reference to reconcile `circle_far_field()` and `tissue_far_field()` prefactors and phases.)*
12. **Boundary conditions:**
    - **Sound-soft (Dirichlet):** $u = 0$ on the obstacle boundary.
    - **Sound-hard (Neumann):** $\partial_n u = 0$ on the obstacle boundary.
    - **Penetrable media:** Continuous contrast support modeled in `src/wave_imaging/forward/tissue.py`.
13. **Sensor model:** Measurements are taken on a circular receiver ring via `sensor_ring(radius, n_sensors)` for illumination angles `inc_angles_deg`. Reciprocity checks verify both direct transpose symmetry ($S \approx S^T$) and directional angular indexing.

---

## 5. Inverse Measurement Model

14. **Measurement definition:** Synthetic observations are modeled as:

    $$d = \mathcal{F}(m) + \eta$$

    where $\mathcal{F}(m)$ is the forward operator evaluated on the discretised grid and $\eta$ represents measurement noise. This explicitly separates discrete numerical solves from the exact continuous physics.

---

## Related Checks

- `tests/test_math_contract.py` — confirms this document exists and verifies the $e^{-i\omega t}$ snapshot convention.
- `tests/test_penetrable_circle_exact.py` — checks `tissue_far_field()` against the exact Fourier–Bessel penetrable cylinder.
- `tests/test_ugp_reciprocity_mapping.py` — checks direct and angular reciprocity indexing.
