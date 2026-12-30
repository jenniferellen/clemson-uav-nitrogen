import numpy as np
from uav_nitrogen_trials import compute_ndre, generate_480_plot_trial, analyze_trial_outcomes


def test_480_plot_rcbd_balance_and_nitrogen_savings():
    df = generate_480_plot_trial()
    assert len(df) == 480
    assert df["site"].nunique() == 3

    _, metrics = analyze_trial_outcomes(df)
    assert metrics["Nitrogen_Reduction_vs_Uniform_Pct"] >= 12.0
    assert abs(metrics["Yield_Delta_VRN_minus_Uniform_bu_ac"]) <= 4.5


def test_ndre_formula_bounds():
    val = compute_ndre(np.array([0.50]), np.array([0.16]))[0]
    assert 0.50 < val < 0.55
