### Summary (`ugp/rigor-upgrades`)

- Added `ugp_diagnostics.py` (Morozov discrepancy, L-curve, IRLS TV-proxy, IoU, and reciprocity checks), `ugp_ablation.py`, `ugp_ls_irls_check.py`, and non-inverse-crime/diagnostics tests.
- Scaled `alpha` sweeps to `||A||_2^2`, resolved Morozov ceiling saturation, generated `reports/ugp/ablation_summary.csv`, `ablation_summary.json`, `ablation_curves.png`, `irls_alpha_sweep.json`, and `notes.md`.
- Note: the IRLS sweep and non-inverse-crime tests currently use the controlled Fredholm-like operator rather than the full `src/wave_imaging/forward/tissue.py` Lippmann-Schwinger volume solver.
