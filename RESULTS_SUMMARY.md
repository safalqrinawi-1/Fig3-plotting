# Figure 3 (bottom panel) — Reproduction Results

Reproduction of the bottom panel of Figure 3 from
*"Atom interferometry at arbitrary orientations and rotation rates."*

- **Script:** `reproduce_fig3_bottom(1).py`
- **Input data:** `fig3_bottom_20230612_runs16_19_filtered.csv` (runs 16–19, 2023-06-12)
- **Output figure:** `fig3_bottom_reproduced.png`
- **Date run:** 2026-06-24

## Method

1. The rotation phase is computed from Eq. (4) of the paper using the measured
   rotation rate (`omega_rad_s`) and orientation (`theta_rad`) for each shot.
2. A fixed-period sinusoid `R = R0 + b1*cos(phi) + b2*sin(phi)` is fit to the
   ratio data by linear least squares. This fixes the fringe period to 2*pi
   while fitting the offset, contrast/amplitude, and phase.
3. SNR is computed as contrast divided by the standard deviation of the fit
   residuals.

## Dataset

| Quantity | Value |
| --- | --- |
| Rows (shots) | 1447 |
| Columns | run, iteration, ratio, omega_mrad_s, omega_rad_s, omega_m_assumed_rad_s, theta_deg, theta_rad, ay_m_s2, az_m_s2, phi_r_eq4_rad, R_fit |

## Fitted results

| Quantity | Value |
| --- | --- |
| Offset R0 | 0.469001 |
| Amplitude C/2 | 0.147914 |
| Contrast C | 0.295828 |
| Phase offset | -1.155710 rad |
| SNR (contrast / residual std) | 4.00 |

## Consistency checks (vs. values stored in the CSV)

| Check | Max absolute difference |
| --- | --- |
| Recomputed phase vs. CSV `phi_r_eq4_rad` | 2.694e-11 rad |
| Recomputed fit vs. CSV `R_fit` | 3.135e-12 |

These near-zero differences confirm the Eq. (4) phase calculation and the
sinusoid fit reproduce the stored reference values.

## Notes

- The contrast (C ≈ 0.30) matches the paper's reported value (≈ 0.32).
- The SNR here (4.00) is computed over **all** valid shots. 


