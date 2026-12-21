"""Public reporting diagnostics for cohorts with known patient correlations."""

import json

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy.stats import chi2

import pase


CODE = "heterogeneity_not_assessed"
NOTICE = (
    "Box 1 heterogeneity categories are not evaluated automatically; "
    "low observed spread does not establish homogeneity."
)


def fit(values, *, method="equal", counts=40, **kwargs):
    """Construct orthogonal x, noise and depth columns within each donor."""
    counts = np.broadcast_to(counts, (len(values),))
    assert np.all(counts % 4 == 0)
    x = np.tile([-1., 1., -1., 1.], counts.sum() // 4)
    noise = np.tile([-1., -1., 1., 1.], counts.sum() // 4)
    depth = x * noise
    r = np.repeat(values, counts)
    y = r * x + np.sqrt(1 - r**2) * noise + depth
    obs = pd.DataFrame(
        {"donor": np.repeat(np.arange(len(values)), counts), "depth": depth},
        index=[f"c{i}" for i in range(len(x))],
    )
    data = AnnData(np.column_stack([x, y]), obs=obs, var=pd.DataFrame(index=["A", "B"]))
    return pase.associate(data, "A", "B", "donor", covariates=["depth"],
                          aggregate=method, **kwargs)


@pytest.mark.parametrize("j", [6, 19, 20])
def test_narrow_equal_interval_still_requires_user_assessment(j):
    values = np.linspace(0.10, 0.15, j)
    result = fit(values)
    row = result.summary().iloc[0]
    assert row.status == "reported" and row.ci_width < 0.2
    assert row.reporting_status == "inferential_with_warnings"
    assert ("small_cohort_calibration_warning" in row.warning_codes) == (j < 20)
    assert "wide_interval" not in row.warning_codes
    assert row.warning_codes.count(CODE) == 1
    assert row.sd_r == pytest.approx(values.std(ddof=1))
    assert row.standard_error == pytest.approx(row.sd_r / np.sqrt(j))
    assert pd.isna(row.tau2) and pd.isna(row.i2) and pd.isna(row.q_pvalue)
    meta = json.loads(json.dumps(result.metadata))
    assert meta["calibration_guaranteed"] is False
    assert meta["warning_codes"] == list(row.warning_codes)
    assert meta["warnings"].count(NOTICE) == 1
    policy = meta["reporting_policy"]
    assert policy["heterogeneity_classified"] is False
    assert policy["i2_unit"] == "percent"
    assert policy["protocol_doi"] == ["10.5281/zenodo.24010816", "10.5281/zenodo.24979657"]


def test_opposing_effects_generate_warnings_without_suppressing_interval():
    result = fit([-.65, .65] * 3)
    row = result.summary().iloc[0]
    assert row.inference_available and row.ci_low < 0 < row.ci_high
    assert row.reporting_status == "inferential_with_warnings"
    assert {"small_cohort_calibration_warning", "wide_interval", CODE} <= set(row.warning_codes)
    assert (row.n_negative, row.n_positive, row.n_zero) == (3, 3, 0)


@pytest.mark.parametrize("method", ["re_hksj", "eb"])
def test_fisher_diagnostics_use_common_effect_precision_and_raw_r(method):
    # Two boundary cases and a patient with too few cells must not enter Q or SD.
    r = np.array([-.31, -.18, -.08, .12, .19, .32])
    n = np.array([32, 40, 48, 68, 92, 132])
    values = [*r, -1., 1., .96]
    counts = [*n, 40, 40, 16]
    equal = fit(values, counts=counts).summary().iloc[0]
    assert equal.n_patients_eligible == 8
    assert equal.sd_r == pytest.approx(np.std(values[:-1], ddof=1))
    result = fit(values, counts=counts, method=method)
    row = result.summary().iloc[0]
    assert row.n_patients_eligible == len(r)
    assert (row.n_negative, row.n_positive) == (3, 3)
    assert row.sd_r == pytest.approx(r.std(ddof=1))
    assert row.tau2 > 0
    # Independent calculation. One covariate beyond the intercept gives k=1.
    z = np.arctanh(r)
    precision = n - 1 - 3
    mean = np.average(z, weights=precision)
    q = np.sum(precision * (z - mean)**2)
    df = len(r) - 1
    assert row.i2 == pytest.approx(100 * (q - df) / q)
    assert row.q_pvalue == pytest.approx(chi2.sf(q, df), rel=1e-10, abs=0)
    assert {CODE, "fisher_variance_approximation"} <= set(row.warning_codes)
    assert NOTICE in result.metadata["warnings"]
    if method == "eb":
        assert row.reporting_status == "individual_estimates_with_warnings"
        assert not row.inference_available and pd.isna(row.ci_width)
        assert row.sd_r != pytest.approx(result.patients.eb_estimate.std())
    else:
        assert row.reporting_status == "inferential_with_warnings"
        assert row.inference_available


@pytest.mark.parametrize("method", ["equal", "re_hksj", "eb"])
@pytest.mark.parametrize("j", [0, 1, 5])
def test_below_floor_only_observed_spread_is_available(method, j):
    values = np.linspace(-.4, .5, 6)
    row = fit(values, counts=[40] * j + [16] * (6 - j), method=method).summary().iloc[0]
    assert row.status == "withheld_policy" and row.reporting_status == "descriptive_only"
    assert row.n_patients_eligible == j
    assert "below_min_patients" in row.warning_codes and CODE not in row.warning_codes
    assert pd.isna(row.tau2) and pd.isna(row.i2) and pd.isna(row.q_pvalue)
    if j < 2:
        assert pd.isna(row.sd_r)
    else:
        assert row.sd_r == pytest.approx(values[:j].std(ddof=1))


@pytest.mark.parametrize("method", ["equal", "re_hksj", "eb"])
def test_identical_observations_do_not_certify_homogeneity(method):
    result = fit([.25] * 6, method=method)
    row = result.summary().iloc[0]
    assert row.sd_r == 0
    if method == "eb":
        assert row.reason == "zero_tau2_complete_pooling"
        assert row.tau2 == row.i2 == 0 and row.q_pvalue == 1
        assert CODE in row.warning_codes
        assert result.patients.eb_ci_low.isna().all()
    else:
        assert row.status == "withheld_technical"
        assert CODE not in row.warning_codes
        assert pd.isna(row.i2) and pd.isna(row.q_pvalue)


def test_small_positive_q_is_truncated_only_for_i2():
    row = fit(np.linspace(-.08, .08, 6), method="re_hksj").summary().iloc[0]
    assert row.status == "reported" and CODE in row.warning_codes
    assert row.i2 == 0 and 0 < row.q_pvalue < 1


def test_disabled_width_warning_and_lower_floor_keep_heterogeneity_notice():
    row = fit([-.5, .5], method="re_hksj", min_patients=2,
              max_ci_width=None).summary().iloc[0]
    assert row.inference_available and row.ci_width > .2
    assert "wide_interval" not in row.warning_codes
    assert {CODE, "below_default_min_patients"} <= set(row.warning_codes)
    assert row.i2 > 0 and row.q_pvalue < .01


def test_forest_plot_prompts_manual_review_even_above_warning_threshold():
    from matplotlib.figure import Figure

    result = fit(np.linspace(.1, .15, 21))
    ax = result.plot_forest(ax=Figure(figsize=(7, 8)).subplots(), title="Example")
    assert "assess heterogeneity" in ax.get_title()
