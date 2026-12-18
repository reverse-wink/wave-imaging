# UGP Ablation Notes (`ugp/rigor-upgrades`)

## Setup
- Synthetic 2D ring-sensor operator (`32` sensors, `256` grid pixels, two-inclusion contrast phantom: `+0.65` and `-0.25`).
- Swept noise fractions: `0.005`, `0.02`, and `0.05` relative to clean data norm.
- Regularization grid scaled to `||A||_2^2` (`logspace(-9, -1, 40)`).

## Key Findings
- **Morozov vs. L-curve:** Morozov tracks noise upward as `alpha` grows (`1.45e-5` -> `9.61e-5` -> `1.54e-4`), keeping `rel_l2` around `0.73` across all three noise levels. L-curve picks smaller `alpha`, fitting noise more aggressively.
- **IRLS TV-proxy:** Reusing `min(mor.alpha, lcur.alpha)` under-regularized the IRLS loop and pushed `rel_l2` up to `0.88`-`1.13`; it should get its own dedicated `alpha` sweep in the next pass.
- **Frequency-hopping BIM:** Matches Morozov-Tikhonov accuracy (`~0.73`-`0.74` `rel_l2`) with similar support IoU (`~0.25`).

## Limitations & Next Step
- The benchmark operator is a controlled Fredholm-like matrix rather than the full Lippmann-Schwinger volume solver, so pair these metrics with a non-inverse-crime check against the existing `wave_imaging` forward/inverse tests before advisor review.
