"""
UAV-Based Multispectral Canopy Indices (NDVI / NDRE) & Variable-Rate Nitrogen Pipeline
Author: Jennifer Ellen Jones, M.S. (FAA Part 107 Remote Pilot)

Replicates a 3-site, 480-plot Randomized Complete Block Design (RCBD) Southeastern corn nitrogen trial:
- 3 South Carolina physiographic sites x 4 replication blocks x 40 plots/block = 480 experimental plots.
- Computes Red-based NDVI and Red-Edge NDRE from calibrated 5-band UAV reflectance at V8 growth stage.
- Normalizes plot NDRE against in-block High-N Reference Strips (240 lb N/ac) to compute the
  Nitrogen Sufficiency Index (NSI = NDRE_target / NDRE_reference).
- Generates variable-rate UAN side-dress prescriptions and compares N efficiency vs. uniform grower rates.
"""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


def compute_ndvi(nir: np.ndarray, red: np.ndarray) -> np.ndarray:
    return (nir - red) / np.clip(nir + red, 1e-8, None)


def compute_ndre(nir: np.ndarray, red_edge: np.ndarray) -> np.ndarray:
    """Normalized Difference Red-Edge Index — resists canopy saturation at V8-VT corn LAI > 3."""
    return (nir - red_edge) / np.clip(nir + red_edge, 1e-8, None)


def quadratic_plateau(n_rate: np.ndarray, a: float, b: float, n_crit: float) -> np.ndarray:
    """Agronomic quadratic-plus-plateau yield response function (bu/ac vs. total lb N/ac)."""
    c = -b / (2.0 * n_crit)
    quad = a + b * n_rate + c * (n_rate ** 2)
    plateau = a + b * n_crit + c * (n_crit ** 2)
    return np.where(n_rate < n_crit, quad, plateau)


def prescribe_sidedress_lb_n(nsi: np.ndarray, preplant_n: np.ndarray, target_goal_n: float = 210.0) -> np.ndarray:
    """
    Translates V8 NDRE Sufficiency Index (NSI) into variable-rate side-dress N (lb N/ac):
    - NSI >= 0.97: non-limiting canopy N -> maintenance minimum side-dress (30 lb N/ac)
    - NSI <  0.97: proportional deficit compensation scaled to sufficiency gap
    """
    base_remaining = np.maximum(0.0, target_goal_n - preplant_n)
    deficit_boost = np.clip((0.97 - nsi) * 420.0, 0.0, 95.0)
    raw = np.where(nsi >= 0.97, 30.0, 0.55 * base_remaining + deficit_boost)
    return np.round(np.clip(raw, 25.0, 165.0), 1)


def generate_480_plot_trial(seed: int = 2025) -> pd.DataFrame:
    """Simulates 3 SC sites x 4 blocks x 40 plots = 480 plots across Uniform, Zero-Check, High-Ref, and UAV-VRN."""
    rng = np.random.default_rng(seed)
    sites = [
        ("Edisto_Coastal_Plain", 204.0, 178.0),
        ("PeeDee_Upper_Coastal", 198.0, 184.0),
        ("Clemson_Piedmont_Bottom", 212.0, 172.0),
    ]
    treatments = ["Zero_N_Check", "High_N_Reference", "Grower_Uniform_210", "UAV_NDRE_VariableRate"]

    records = []
    plot_seq = 1
    for site_name, yield_max, true_ncrit in sites:
        for block in range(1, 5):
            block_soil_mineral_n = float(rng.normal(28.0, 9.0))  # residual soil N heterogeneity
            # First establish block High-N Reference NDRE (~0.62 at V8)
            ref_ndre_anchor = float(np.clip(0.615 + 0.0006 * block_soil_mineral_n + rng.normal(0, 0.008), 0.58, 0.66))

            for p in range(40):
                trt = treatments[p % 4]
                if trt == "Zero_N_Check":
                    preplant_n = 0.0
                elif trt == "High_N_Reference":
                    preplant_n = 120.0
                else:
                    preplant_n = 60.0

                available_v8_n = preplant_n + max(5.0, block_soil_mineral_n + float(rng.normal(0.0, 11.0)))

                # Multispectral 5-band surface reflectance at V8 flight (730nm Red-Edge, 668nm Red, 840nm NIR)
                n_status = np.clip(available_v8_n / 135.0, 0.25, 1.08)
                nir = float(np.clip(0.46 + 0.07 * n_status + rng.normal(0, 0.010), 0.35, 0.58))
                red = float(np.clip(0.068 - 0.026 * n_status + rng.normal(0, 0.003), 0.032, 0.095))
                red_edge = float(np.clip(0.195 - 0.062 * n_status + rng.normal(0, 0.005), 0.115, 0.240))

                ndvi = float(compute_ndvi(np.array([nir]), np.array([red]))[0])
                ndre = float(compute_ndre(np.array([nir]), np.array([red_edge]))[0])
                nsi = min(1.03, ndre / ref_ndre_anchor)

                if trt == "Zero_N_Check":
                    sidedress_n = 0.0
                elif trt == "High_N_Reference":
                    sidedress_n = 120.0
                elif trt == "Grower_Uniform_210":
                    sidedress_n = 150.0  # 60 preplant + 150 side-dress = 210 lb N/ac flat
                else:
                    sidedress_n = float(prescribe_sidedress_lb_n(np.array([nsi]), np.array([preplant_n]))[0])

                total_applied_n = preplant_n + sidedress_n
                effective_n = total_applied_n + max(0.0, block_soil_mineral_n - 18.0)

                # Agronomic quadratic-plateau grain yield response (bu/ac @ 15.5% moisture)
                b_slope = 1.18
                a_intercept = yield_max - 0.5 * b_slope * true_ncrit
                expected_bu = float(quadratic_plateau(np.array([effective_n]), a_intercept, b_slope, true_ncrit)[0])
                grain_yield_bu_ac = round(max(65.0, expected_bu + float(rng.normal(0.0, 5.2))), 1)

                records.append(
                    {
                        "plot_id": f"CU-N-{plot_seq:03d}",
                        "site": site_name,
                        "block": block,
                        "treatment": trt,
                        "preplant_n_lb_ac": preplant_n,
                        "v8_ndvi": round(ndvi, 4),
                        "v8_ndre": round(ndre, 4),
                        "ndre_sufficiency_index": round(nsi, 4),
                        "sidedress_n_lb_ac": sidedress_n,
                        "total_applied_n_lb_ac": total_applied_n,
                        "grain_yield_bu_ac": grain_yield_bu_ac,
                        "nue_bu_per_lb_n": round(grain_yield_bu_ac / total_applied_n, 2) if total_applied_n > 0 else np.nan,
                    }
                )
                plot_seq += 1

    return pd.DataFrame(records)


def analyze_trial_outcomes(df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    summary = (
        df.groupby("treatment")
        .agg(
            plots=("plot_id", "count"),
            mean_v8_ndre=("v8_ndre", "mean"),
            mean_total_n_lb_ac=("total_applied_n_lb_ac", "mean"),
            mean_yield_bu_ac=("grain_yield_bu_ac", "mean"),
            sd_yield_bu_ac=("grain_yield_bu_ac", "std"),
            mean_nue_bu_lb=("nue_bu_per_lb_n", "mean"),
        )
        .round(2)
        .reset_index()
    )

    # Fit quadratic-plateau curve across all plots
    popt, _ = curve_fit(
        quadratic_plateau,
        df["total_applied_n_lb_ac"].to_numpy(),
        df["grain_yield_bu_ac"].to_numpy(),
        p0=[85.0, 1.15, 180.0],
        bounds=([30.0, 0.2, 110.0], [150.0, 2.5, 250.0]),
    )

    unif = summary[summary["treatment"] == "Grower_Uniform_210"].iloc[0]
    vrn = summary[summary["treatment"] == "UAV_NDRE_VariableRate"].iloc[0]
    n_reduction_pct = ((unif["mean_total_n_lb_ac"] - vrn["mean_total_n_lb_ac"]) / unif["mean_total_n_lb_ac"]) * 100.0

    metrics = {
        "Total_Experimental_Plots": len(df),
        "Sites_Evaluated": int(df["site"].nunique()),
        "Fitted_Agronomic_Plateau_N_lb_ac": round(float(popt[2]), 1),
        "Uniform_Mean_N_lb_ac": float(unif["mean_total_n_lb_ac"]),
        "UAV_VRN_Mean_N_lb_ac": float(vrn["mean_total_n_lb_ac"]),
        "Nitrogen_Reduction_vs_Uniform_Pct": round(float(n_reduction_pct), 2),
        "Yield_Delta_VRN_minus_Uniform_bu_ac": round(float(vrn["mean_yield_bu_ac"] - unif["mean_yield_bu_ac"]), 2),
    }
    return summary, metrics


def main() -> None:
    out_dir = Path("output")
    out_dir.mkdir(exist_ok=True)

    trial_df = generate_480_plot_trial()
    summary_df, metrics = analyze_trial_outcomes(trial_df)

    trial_df.to_csv(out_dir / "clemson_480plot_uav_nitrogen_data.csv", index=False)
    summary_df.to_csv(out_dir / "treatment_agronomic_summary.csv", index=False)

    print("=== Clemson 3-Site, 480-Plot UAV Multispectral Nitrogen Trial Summary ===")
    print(summary_df.to_string(index=False))
    print("\nQuadratic-Plateau & VRN Efficiency Diagnostics:", metrics)


if __name__ == "__main__":
    main()
