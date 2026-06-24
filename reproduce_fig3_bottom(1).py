#!/usr/bin/env python3
"""
Reproduce the bottom panel of Figure 3 from:
"Atom interferometry at arbitrary orientations and rotation rates"

Usage:
    python reproduce_fig3_bottom.py
or:
    python reproduce_fig3_bottom.py path/to/data.csv --output fig3_bottom.png
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# Experimental/model constants used for Eq. (4)
T = 10e-3                    # pulse separation, s (2T = 20 ms)
T_TOF = 20e-3                # time of flight before first pulse, s
EPSILON = -0.013             # mirror rotation-rate correction
LAMBDA_RB = 780.240e-9       # Raman wavelength, m
K_EFF = 4.0 * np.pi / LAMBDA_RB
HBAR = 1.054571817e-34       # J s
ATOMIC_MASS = 1.66053906660e-27
M_RB87 = 86.9091805310 * ATOMIC_MASS
G = -9.806                   # m/s^2, sign convention used in the paper
Z_MOT_0 = 0.128              # atom-mirror distance at release, m
ACCELEROMETER_OFFSET = 0.096 # mirror-to-accelerometer proof mass, m
D_M = 0.007                  # mirror surface-to-rotation-center distance, m


def calculate_rotation_phase(data: pd.DataFrame) -> np.ndarray:
    """Calculate the inertial-pointing rotation phase from Eq. (4)."""
    theta = data["theta_rad"].to_numpy(dtype=float)
    omega = data["omega_rad_s"].to_numpy(dtype=float)

    # The desired mirror motion is -omega. The paper applies
    # Omega_m -> (1 + epsilon) Omega_m, with epsilon = -0.013.
    omega_m = -(1.0 + EPSILON) * omega

    # Lever arms at the first Raman pulse.
    z_ma_0 = Z_MOT_0 + 0.5 * G * T_TOF**2 * np.cos(theta)
    z_ca_0 = z_ma_0 + ACCELEROMETER_OFFSET

    bracket = (
        -2.0 * G * np.sin(theta) * (T + T_TOF) * (omega + omega_m)
        - G * np.sin(theta) * omega_m * T
        + z_ca_0 * omega**2
        - (
            2.0 * z_ma_0
            + D_M
            + 3.0 * T
            * (G * np.cos(theta) * T_TOF - HBAR * K_EFF / M_RB87)
        )
        * omega_m**2
        - 3.0
        * G
        * np.cos(theta)
        * T_TOF
        * T
        * (omega + omega_m) ** 2
    )

    return K_EFF * T**2 * bracket


def fit_fixed_period_sinusoid(
    phase: np.ndarray, ratio: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """
    Fit R = b0 + b1*cos(phi) + b2*sin(phi).

    This fixes the fringe period to 2*pi while fitting offset,
    contrast/amplitude, and phase.
    """
    design = np.column_stack(
        [np.ones_like(phase), np.cos(phase), np.sin(phase)]
    )
    coefficients, *_ = np.linalg.lstsq(design, ratio, rcond=None)
    fitted = design @ coefficients
    return coefficients, fitted


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "csv",
        nargs="?",
        default="fig3_bottom_20230612_runs16_19_filtered.csv",
        help="Path to the experimental CSV file.",
    )
    parser.add_argument(
        "--output",
        default="fig3_bottom_reproduced.png",
        help="Output image path.",
    )
    args = parser.parse_args()

    csv_path = Path(args.csv)
    output_path = Path(args.output)

    data = pd.read_csv(csv_path)

    required = {"ratio", "omega_rad_s", "theta_rad"}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Missing required CSV columns: {sorted(missing)}")

    phase = calculate_rotation_phase(data)
    ratio = data["ratio"].to_numpy(dtype=float)

    valid = np.isfinite(phase) & np.isfinite(ratio)
    phase = phase[valid]
    ratio = ratio[valid]

    coefficients, fitted = fit_fixed_period_sinusoid(phase, ratio)
    offset, cosine_coefficient, sine_coefficient = coefficients

    amplitude = np.hypot(cosine_coefficient, sine_coefficient)
    contrast = 2.0 * amplitude
    fitted_phase = np.arctan2(
        sine_coefficient, cosine_coefficient
    )

    # SNR = contrast / standard deviation of the fit residuals.
    residual_std = np.std(ratio - fitted)
    snr = contrast / residual_std

    # Check against the phase already stored in the supplied CSV.
    if "phi_r_eq4_rad" in data.columns:
        stored_phase = data.loc[valid, "phi_r_eq4_rad"].to_numpy(dtype=float)
        max_phase_error = np.max(np.abs(phase - stored_phase))
        print(
            "Maximum |recomputed phase - CSV phase|: "
            f"{max_phase_error:.3e} rad"
        )

    # Check against the stored fitted curve, when present.
    if "R_fit" in data.columns:
        stored_fit = data.loc[valid, "R_fit"].to_numpy(dtype=float)
        max_fit_error = np.max(np.abs(fitted - stored_fit))
        print(
            "Maximum |recomputed fit - CSV R_fit|: "
            f"{max_fit_error:.3e}"
        )

    print(f"Fitted offset R0: {offset:.6f}")
    print(f"Fitted amplitude C/2: {amplitude:.6f}")
    print(f"Fitted contrast C: {contrast:.6f}")
    print(f"Fitted phase offset: {fitted_phase:.6f} rad")
    print(f"SNR (contrast / residual std): {snr:.2f}")

    phase_line = np.linspace(-20.0, 12.0, 1600)
    ratio_line = (
        offset
        + cosine_coefficient * np.cos(phase_line)
        + sine_coefficient * np.sin(phase_line)
    )

    fig, ax = plt.subplots(figsize=(7.0, 3.0))

    # Low alpha makes dense regions appear darker, matching the paper.
    ax.scatter(
        phase,
        ratio,
        s=8,
        color="black",
        alpha=0.18,
        edgecolors="none",
        rasterized=True,
    )
    ax.plot(phase_line, ratio_line, color="blue", linewidth=2.2)

    ax.set_xlim(-20, 12)
    ax.set_ylim(0.28, 0.70)
    ax.set_xticks(np.arange(-20, 11, 5))
    ax.set_yticks(np.arange(0.3, 0.71, 0.1))
    ax.set_xlabel("Rotation phase (rad)")
    ax.set_ylabel("Ratio")

    fig.tight_layout()
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    print(f"Saved figure to: {output_path.resolve()}")


if __name__ == "__main__":
    main()
