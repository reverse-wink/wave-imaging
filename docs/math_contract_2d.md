# 2D Wave-Imaging Mathematical Contract (Phase 1)

This contract binds the conventions currently used by `src/wave_imaging/` and marks
items that still require Phase 2 numerical verification before solver edits.

1. **Physical field:** Time-harmonic scalar acoustic wavefield $u(\mathbf{x})$ (pressure/potential proxy).
2. **Time convention:** $\exp(-i\omega t)$, matching `snapshot(field, phase)` in `src/wave_imaging/waves.py`.
3. **Background medium:** Homogeneous 2D acoustic fluid with sound speed $c_0$ and constant density (variable density is deferred to Phase 4).
4. **Wavenumber:** $k = \omega / c_0 = 2\pi f / c_0$ via `wavenumber(frequency_hz, sound_speed=1540.0)`.
5. **Spatial coordinate units & regime split:**
   - `wavenumber()` uses SI units ($\mathrm{Hz}$, $\mathrm{m/s}$, $\mathrm{rad/m}$).
   - Current grids (`make_grid`) and UGP benchmark scripts operate in dimensionless/normalized coordinates, not calibrated SI tissue scans.
6. **Material contrast:** $m(\mathbf{x}) = (c_0 / c(\mathbf{x}))^2 - 1$ (constant-density Helmholtz contrast).
7. **Governing Helmholtz equation:** $(\Delta + k^2) u = 0$ in homogeneous regions; Lippmann-Schwinger volume form $(I - k^2 G \operatorname{diag}(m)) u_{\mathrm{int}} = u_{\mathrm{inc}}$ on active support.
8. **Incident field:** Plane wave $u^{\mathrm{inc}}(\mathbf{x}; \hat{\mathbf{d}}) = \exp(i k \hat{\mathbf{d}} \cdot \mathbf{x})$ with $\hat{\mathbf{d}} = (\cos\theta, \sin\theta)$.
9. **Green's function:** $\Phi(\mathbf{x}, \mathbf{y}) = \frac{i}{4} H_0^{(1)}(k |\mathbf{x} - \mathbf{y}|)$ for $|\mathbf{x} - \mathbf{y}| > 0$ under $\exp(-i\omega t)$ (guarded with `eps = 1e-6` where noted).
10. **Scattered field:** $u^{\mathrm{sc}} = u - u^{\mathrm{inc}}$.
11. **Far-field convention:** Asymptotic scattering amplitude $u^{\infty}(\hat{\mathbf{x}})$ (Phase 2 audit required to reconcile `circle_far_field()` and `tissue_far_field()` prefactors/phases).
12. **Boundary conditions:** Sound-soft (Dirichlet $u = 0$), sound-hard (Neumann $\partial_n u = 0$), and penetrable contrast support in `tissue.py`.
13. **Sensor model:** Receiver ring `sensor_ring(radius, n_sensors)` and illumination angles `inc_angles_deg`; reciprocity indexing must be verified against directional conventions.
14. **Measurement definition:** $d = \mathcal{F}(m) + \eta$, explicitly separating discrete-system solves from exact continuous physics.
