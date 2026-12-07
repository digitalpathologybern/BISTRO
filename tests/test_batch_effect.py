"""
Tests of the FOV (field of view) batch-effect stage: the class gate, the
likelihood-ratio p-value, the bootstrap, the per-layer evaluation and the
layer loop.

Everything runs in process on synthetic data, without network access:

    python -m pytest tests/test_batch_effect.py
"""
import math
import os
import pickle
import types

import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from scipy.stats import chi2

import helpers
from helpers import (
    CONSTANT_MIN_SHARE, LRT_ZERO_TOL, ROWSUM_REL_TOL, SCRAN_CONSTANT_ABOVE,
    bootstrap_var_ci, classify_layer_response, lrt_pvalue,
)

SEED = 20261110


# ============================================================================
# classify_layer_response
# ============================================================================

def _constant(n, value=10000.0):
    return np.full(n, value, dtype=np.float64)


def test_gate_thresholds_are_the_documented_constants():
    assert ROWSUM_REL_TOL == 1e-6
    assert CONSTANT_MIN_SHARE == 0.999
    assert SCRAN_CONSTANT_ABOVE == 50000
    assert helpers.CONSTANT_SUM_METHODS == ('cp100', 'cp10k', 'cpm')


def test_gate_constant_with_005_percent_zero_rows_is_constant_by_share():
    L = _constant(20000)
    L[:10] = 0.0                                   # 0.05 percent of the cells
    g = classify_layer_response(L, 'cp10k', len(L))
    assert g['response_class'] == 'constant_sum'
    assert g['response'] is None
    assert g['share_within_tol'] == pytest.approx(0.9995)
    assert g['share_within_tol'] >= CONSTANT_MIN_SHARE
    assert g['n_zero_rowsum'] == 10
    assert g['class_name_check'] == 'agree'


def test_gate_constant_with_02_percent_zero_rows_is_constant_by_second_rule():
    L = _constant(20000)
    L[:40] = 0.0                                   # 0.2 percent, below the share rule
    g = classify_layer_response(L, 'cpm', len(L))
    assert g['share_within_tol'] == pytest.approx(0.998)
    assert g['share_within_tol'] < CONSTANT_MIN_SHARE
    assert g['response_class'] == 'constant_sum'   # every deviating cell is exactly 0
    assert g['n_zero_rowsum'] == 40


def test_gate_02_percent_nonzero_deviants_is_not_constant():
    L = _constant(20000)
    L[:40] = 9000.0                                # deviating cells that are not empty
    g = classify_layer_response(L, 'cp10k', len(L))
    assert g['response_class'] == 'library_size'
    assert g['class_name_check'].startswith('disagree')


def test_gate_float_rounding_of_a_constant_layer_is_constant():
    rng = np.random.default_rng(SEED)
    L = 100.0 * (1.0 + 1e-9 * rng.standard_normal(5000))
    g = classify_layer_response(L, 'cp100', len(L))
    assert g['response_class'] == 'constant_sum'
    assert g['rowsum_median'] == pytest.approx(100.0, rel=1e-8)
    assert g['rowsum_rel_spread'] < 1e-8


def test_gate_signed_sums_are_pearson_residual():
    rng = np.random.default_rng(SEED)
    L = rng.normal(-3.0, 20.0, size=5000)
    g = classify_layer_response(L, 'scTransform', len(L))
    assert g['response_class'] == 'pearson_residual'
    assert g['response'] == 'mean_residual_clipped'
    assert g['n_neg_rowsum'] == int((L < 0).sum()) > 0
    assert g['class_name_check'] == 'agree'


def test_gate_non_finite_sum_is_pearson_residual():
    rng = np.random.default_rng(SEED)
    L = rng.lognormal(5.0, 0.3, size=2000)
    L[7] = np.nan
    g = classify_layer_response(L, 'none', len(L))
    assert g['response_class'] == 'pearson_residual'
    assert g['n_nonfinite_rowsum'] == 1
    assert g['n_neg_rowsum'] == 0


def test_gate_library_size_with_one_percent_spread():
    rng = np.random.default_rng(SEED)
    L = 500.0 * (1.0 + 0.01 * rng.standard_normal(5000))
    g = classify_layer_response(L, 'none', len(L))
    assert g['response_class'] == 'library_size'
    assert g['response'] == 'log1p_rowsum'
    assert g['rowsum_rel_spread'] == pytest.approx(0.01, rel=0.1)
    assert g['share_within_tol'] < 0.01
    assert g['class_name_check'] == 'agree'


def test_gate_scran_cross_check_follows_the_cell_count():
    rng = np.random.default_rng(SEED)
    varying = rng.lognormal(5.0, 0.3, size=3000)
    # below the 50,000-cell subsample scran computes its size factors: genuine
    small = classify_layer_response(varying, 'scran', 2000)
    assert small['response_class'] == 'library_size'
    assert small['class_name_check'] == 'agree'
    # above it the method list expects a constant layer; the data rule decides
    large = classify_layer_response(varying, 'scran', 60000)
    assert large['response_class'] == 'library_size'
    assert large['class_name_check'].startswith('disagree')
    const = classify_layer_response(_constant(3000, 1.0), 'scran', 60000)
    assert const['response_class'] == 'constant_sum'
    assert const['class_name_check'] == 'agree'


# ============================================================================
# lrt_pvalue
# ============================================================================

def _models(lr_stat, llf_restricted=-1234.5):
    restricted = types.SimpleNamespace(llf=llf_restricted)
    full = types.SimpleNamespace(llf=llf_restricted + lr_stat / 2.0)
    return restricted, full


@pytest.mark.parametrize("stat, expected", [
    (0.0, 1.0), (-1e-7, 1.0), (1e-7, 1.0), (5e-4, 1.0),
    (2e-3, 0.482), (2.706, 0.0500),
])
def test_lrt_pvalue_boundary_mixture_with_zero_tolerance(stat, expected):
    # llf_restricted = 0 keeps the statistic exact at the 1e-7 level
    p = lrt_pvalue(*_models(stat, llf_restricted=0.0))
    if expected == 1.0:
        assert p == 1.0
    else:
        assert p == pytest.approx(expected, abs=5e-4)
        assert p == pytest.approx(0.5 * chi2.sf(stat, 1), rel=1e-12)


def test_lrt_pvalue_tolerance_is_absolute_1e_3():
    assert LRT_ZERO_TOL == 1e-3
    assert lrt_pvalue(*_models(0.99e-3, 0.0)) == 1.0
    assert lrt_pvalue(*_models(1.01e-3, 0.0)) == pytest.approx(
        0.5 * chi2.sf(1.01e-3, 1))


def test_lrt_pvalue_other_branches_are_unchanged():
    stat = 5.0
    r, f = _models(stat, 0.0)
    assert lrt_pvalue(r, f, n_vc=1, boundary=False) == pytest.approx(chi2.sf(stat, 1))
    assert lrt_pvalue(r, f, n_vc=2) == pytest.approx(
        0.5 * (chi2.sf(stat, 2) + chi2.sf(stat, 1)))


# ============================================================================
# Synthetic slide
# ============================================================================

def _synthetic_slide(n_fov=12, n_genes=40, tau2=0.05, sigma2=0.16,
                     slope=-0.01, seed=SEED, nested=False):
    """Cells in FOVs with a tissue factor, a FOV effect and a drift on log
    library size. With nested=True each FOV belongs to one of 6 patients."""
    rng = np.random.default_rng(seed)
    rows = []
    n_pat = 6
    patient_eff = rng.normal(0.0, math.sqrt(0.02), n_pat)
    for j in range(n_fov):
        n_j = int(rng.integers(60, 140))
        u = rng.normal(0.0, math.sqrt(tau2)) + slope * j
        pat = j % n_pat
        p_tumour = 0.2 + 0.6 * j / max(n_fov - 1, 1)
        tissue = rng.choice(['stroma', 'tumour', 'immune'], size=n_j,
                            p=[(1 - p_tumour) * 0.7, p_tumour, (1 - p_tumour) * 0.3])
        tissue_eff = pd.Series(tissue).map(
            {'stroma': 0.0, 'tumour': 0.4, 'immune': -0.3}).to_numpy()
        log_l = (5.5 + tissue_eff + u + (patient_eff[pat] if nested else 0.0)
                 + rng.normal(0.0, math.sqrt(sigma2), n_j))
        for i in range(n_j):
            rows.append((3 * j + 5, tissue[i], f'P{pat}',
                         'primary' if pat % 2 else 'metastasis', log_l[i], u))
    obs = pd.DataFrame(rows, columns=['fov', 'tissue_annotations', 'patient',
                                      'location', 'log_l', 'u_true'])
    obs.index = [f'c_{i}' for i in range(len(obs))]
    gene_p = rng.dirichlet(np.ones(n_genes))
    counts = rng.poisson(np.exp(obs['log_l'].to_numpy())[:, None] * gene_p[None, :])
    counts = counts.astype(np.float64)
    counts[counts.sum(axis=1) == 0, 0] = 1.0
    genes = [f'g{k}' for k in range(n_genes)]
    return obs, pd.DataFrame(counts, index=obs.index, columns=genes)


def _layers_from_counts(counts, obs, seed=SEED):
    rng = np.random.default_rng(seed + 1)
    total = counts.sum(axis=1)
    cp10k = counts.div(total, axis=0) * 1e4
    # signed standardized residuals with a FOV shift, and two extreme entries
    mu = counts.mean(axis=0)
    resid = (counts - mu) / np.sqrt(mu + 1e-9)
    fov_shift = obs['fov'].map(
        {f: s for f, s in zip(sorted(obs['fov'].unique()),
                              rng.normal(0, 0.3, obs['fov'].nunique()))})
    resid = resid.add(fov_shift, axis=0)
    resid.iloc[3, 2] = -1e7
    resid.iloc[11, 5] = 4e3
    return {'none': counts, 'cp10k': cp10k, 'scTransform': resid}


def _fake_sdata(obs, counts):
    import anndata as ad
    adata = ad.AnnData(X=sparse.csr_matrix(counts.to_numpy()),
                       obs=obs[['fov', 'tissue_annotations', 'patient',
                                'location']].copy())
    adata.var_names = list(counts.columns)
    return types.SimpleNamespace(tables={'filtered': adata})


@pytest.fixture(scope='module')
def slide(tmp_path_factory):
    obs, counts = _synthetic_slide()
    layers = _layers_from_counts(counts, obs)
    norm_dir = tmp_path_factory.mktemp('run') / 'norm'
    norm_dir.mkdir()
    norm_map = {}
    for name, frame in layers.items():
        path = norm_dir / f'demo_counts_{name}.csv'
        frame.to_csv(path)
        norm_map[name] = str(path)
    return obs, counts, layers, norm_map


# ============================================================================
# The loader (float64 row sums before the float32 cast)
# ============================================================================

def test_loader_stores_float64_row_sums_and_gene_count(slide):
    from data_loader import load_layer_into_spatialdata, unload_layer
    obs, counts, layers, norm_map = slide
    sd = _fake_sdata(obs, counts)
    load_layer_into_spatialdata(sd, 'cp10k', norm_map)
    tbl = sd.tables['filtered']
    stored = tbl.obs['rowsum64__cp10k'].to_numpy()
    assert stored.dtype == np.float64
    csv64 = pd.read_csv(norm_map['cp10k'], index_col=0).sum(axis=1).to_numpy()
    assert np.array_equal(stored, csv64)
    # constant to rounding in float64, while a float32 row sum is not
    assert np.max(np.abs(stored / 1e4 - 1.0)) < 1e-10
    layer32 = np.asarray(tbl.layers['cp10k'])
    assert layer32.dtype == np.float32
    assert tbl.uns['n_genes__cp10k'] == counts.shape[1]
    unload_layer(sd, 'cp10k')
    assert 'cp10k' not in tbl.layers
    assert 'rowsum64__cp10k' not in tbl.obs.columns
    assert 'n_genes__cp10k' not in tbl.uns


def test_loader_refuses_a_csv_whose_cells_differ_from_obs(slide, tmp_path):
    from data_loader import load_layer_into_spatialdata
    obs, counts, layers, norm_map = slide
    shuffled = layers['none'].iloc[::-1]
    path = tmp_path / 'demo_counts_none.csv'
    shuffled.to_csv(path)
    sd = _fake_sdata(obs, counts)
    with pytest.raises(AssertionError, match='CSV index differs'):
        load_layer_into_spatialdata(sd, 'none', {'none': str(path)})


def test_loader_propagates_a_missing_value_into_the_row_sum(slide, tmp_path):
    from data_loader import load_layer_into_spatialdata
    obs, counts, layers, norm_map = slide
    frame = layers['none'].copy()
    frame.iloc[4, 1] = np.nan
    path = tmp_path / 'demo_counts_none.csv'
    frame.to_csv(path)
    sd = _fake_sdata(obs, counts)
    load_layer_into_spatialdata(sd, 'none', {'none': str(path)})
    stored = sd.tables['filtered'].obs['rowsum64__none'].to_numpy()
    assert np.isnan(stored[4]) and np.isfinite(np.delete(stored, 4)).all()


# ============================================================================
# evaluate_batch_effect_single_layer
# ============================================================================

@pytest.fixture(scope='module')
def results(slide):
    import batch_effect as be
    from data_loader import load_layer_into_spatialdata
    obs, counts, layers, norm_map = slide
    sd = _fake_sdata(obs, counts)
    out = {}
    for name in ('none', 'cp10k', 'scTransform'):
        load_layer_into_spatialdata(sd, name, norm_map)
        out[name] = be.evaluate_batch_effect_single_layer(
            sd, name, 'synthetic', 'CosMx', n_boot_ci=0, code_version='test')
    out['full'] = be.evaluate_batch_effect_single_layer(
        sd, 'none', 'synthetic', 'CosMx', n_boot_ci=0, save_models='full',
        diagnostic_fov_ols=True, code_version='test')
    return out


def test_library_size_layer_is_fitted(results, slide):
    import batch_effect as be
    obs = slide[0]
    r = results['none']
    assert r['response_class'] == 'library_size'
    assert r['fit_status'] == 'fitted'
    assert r['response_scale'] == 'log1p'
    assert r['converged_ml'] is True and r['converged_reml'] is True
    assert r['n_cells'] == len(obs) and r['n_fov'] == obs['fov'].nunique()
    assert r['n_cells_dropped_missing_labels'] == 0 and r['n_fovs_dropped'] == 0
    assert r['ci_method'] == 'none' and r['n_boot_ok'] == 0
    assert np.isnan(r['var_ci_lower']) and np.isnan(r['icc_ci_lower'])
    assert r['lrt_reference'] == '0.5*chi2_1+0.5*chi2_0'
    assert r['lrt_zero_tol'] == LRT_ZERO_TOL
    assert r['bic_convention'] == 'residual_variance_counted'
    assert r['drift_response'] == 'random_intercept' and r['drift_axis'] == 'rank'
    assert r['code_version'] == 'test'
    assert r['response_degenerate'] is False
    assert np.isnan(r['aic_with_fov']) and np.isnan(r['bic_with_fov'])
    assert r['lrt_pvalue'] < 1e-6 and r['delta_bic'] > 0
    assert set(be._summary_row(r)).isdisjoint(be.NON_SCALAR_KEYS)


def test_bic_counts_the_residual_variance_on_both_sides(results):
    r = results['none']
    n = r['n_cells']
    assert r['log_n_cells'] == pytest.approx(math.log(n))
    # delta BIC = Lambda - log N
    assert r['delta_bic'] == pytest.approx(r['lrt_statistic'] - math.log(n), abs=1e-6)
    # bic_no_fov exceeds the plain OLS criterion (mean parameters only) by log N
    ols = r['model_no_fov']
    plain_bic = -2.0 * ols['llf'] + math.log(ols['nobs']) * len(ols['params'])
    assert r['bic_no_fov'] - plain_bic == pytest.approx(math.log(n), abs=1e-6)
    full = results['full']
    assert r['bic_no_fov'] - full['model_no_fov'].bic == pytest.approx(math.log(n), abs=1e-6)
    assert r['aic_no_fov'] - full['model_no_fov'].aic == pytest.approx(2.0, abs=1e-6)


def test_share_shrinkage_and_shift_follow_their_formulas(results):
    r = results['none']
    tau2, sigma2 = r['var_random_intercept_reml'], r['sigma2_reml']
    assert r['icc_reml'] == pytest.approx(tau2 / (tau2 + sigma2), rel=1e-12)
    assert np.isnan(r['icc_patient_reml'])
    assert r['tau2_at_boundary'] is False
    re = r['random_effects_mixedlm_model_random_intercept']
    n_j = re['n_cells'].astype(float)
    expected = n_j * tau2 / (n_j * tau2 + sigma2)
    assert np.allclose(re['shrinkage'], expected)
    assert r['shrinkage_factor'] == pytest.approx(float(np.median(expected)))
    assert int(re['n_cells'].sum()) == r['n_cells']
    assert np.allclose(re['relative_bias'], np.exp(re['random_intercept']) - 1)
    # the (n_fov - 1) exponent, on the slope of u_j against the FOV index
    assert r['bias_shift_pct'] == pytest.approx(
        100.0 * (math.exp((r['n_fov'] - 1) * abs(r['drift_slope'])) - 1.0), rel=1e-12)
    from scipy.stats import linregress
    srt = re.sort_values('fov')
    fit = linregress(np.arange(len(srt)), srt['random_intercept'])
    assert r['drift_slope'] == pytest.approx(fit.slope, rel=1e-10)
    assert r['drift_pearson_p'] == pytest.approx(fit.pvalue, rel=1e-10)
    fit_id = linregress(srt['fov'].astype(float), srt['random_intercept'])
    assert r['drift_slope_fovid'] == pytest.approx(fit_id.slope, rel=1e-10)


def test_library_size_response_is_log1p_of_the_float64_row_sum(results, slide):
    counts = slide[1]
    y = np.log1p(counts.sum(axis=1).to_numpy())
    assert results['none']['response_sd'] == pytest.approx(float(np.std(y)), rel=1e-12)


def test_constant_sum_layer_is_not_fitted(results, slide):
    import batch_effect as be
    obs = slide[0]
    r = results['cp10k']
    assert r['response_class'] == 'constant_sum'
    assert r['fit_status'] == 'not_applicable_constant_library_size'
    assert r['response'] is None and r['response_scale'] is None
    assert r['response_degenerate'] is True
    for col in ('delta_bic', 'lrt_pvalue', 'lrt_statistic', 'bic_no_fov',
                'bic_melm', 'var_random_intercept_reml', 'sigma2_reml',
                'icc_reml', 'drift_pearson_r', 'drift_pearson_p', 'drift_slope',
                'bias_shift_pct', 'shrinkage_factor', 'var_ci_lower'):
        assert np.isnan(r[col]), col
    assert r['n_cells'] == len(obs) and r['n_fov'] == obs['fov'].nunique()
    assert r['share_within_tol'] == 1.0
    re = r['random_effects_mixedlm_model_random_intercept']
    assert len(re) == obs['fov'].nunique()            # one row per FOV, no values
    assert re['random_intercept'].isna().all() and re['relative_bias'].isna().all()
    assert (re['fit_status'] == 'not_applicable_constant_library_size').all()
    assert int(re['n_cells'].sum()) == len(obs)
    for key in ('model_no_fov', 'mixedlm_model_ml', 'mixedlm_model_reml'):
        assert r[key] is None
    row = be._summary_row(r)
    assert 'model_no_fov' not in row and row['response'] is None


def test_pearson_residual_layer_is_fitted_on_the_bounded_mean(results, slide):
    obs, counts, layers, _ = slide
    r = results['scTransform']
    assert r['response_class'] == 'pearson_residual'
    assert r['response'] == 'mean_residual_clipped'
    assert r['response_scale'] == 'residual_mean'
    assert r['fit_status'] == 'fitted'
    n = len(obs)
    bound = math.sqrt(n / 30.0)
    assert r['residual_bound'] == pytest.approx(bound)
    resid = layers['scTransform'].to_numpy().astype(np.float32).astype(np.float64)
    assert r['n_clipped'] == int((np.abs(resid) > bound).sum()) >= 2
    assert r['n_cells_clipped'] == int((np.abs(resid) > bound).any(axis=1).sum())
    y = np.clip(resid, -bound, bound).mean(axis=1)
    assert r['response_sd'] == pytest.approx(float(np.std(y)), rel=1e-9)
    assert np.isfinite(r['icc_reml']) and 0.0 < r['icc_reml'] < 1.0
    assert 0.0 < r['resp_extreme_share'] < 1.0
    # no relative bias and no bias shift on a residual response
    assert np.isnan(r['bias_shift_pct'])
    re = r['random_effects_mixedlm_model_random_intercept']
    assert re['relative_bias'].isna().all()
    assert np.isfinite(r['drift_pearson_r']) and np.isfinite(r['drift_slope'])
    assert r['delta_bic'] == pytest.approx(
        r['lrt_statistic'] - math.log(n), abs=1e-6)


def test_light_and_full_models(results):
    light, full = results['none'], results['full']
    for key in ('mixedlm_model_ml', 'mixedlm_model_reml'):
        m = light[key]
        assert set(m) == {'params', 'bse', 'cov_re', 'vcomp', 'scale', 'llf',
                          'converged', 'nobs'}
    assert set(light['model_no_fov']) == {'params', 'bse', 'llf', 'nobs'}
    assert light['model_with_fov'] is None
    assert light['mixedlm_model_reml']['scale'] == pytest.approx(light['sigma2_reml'])
    assert float(light['mixedlm_model_reml']['cov_re'].iloc[0, 0]) == pytest.approx(
        light['var_random_intercept_reml'])
    pickle.loads(pickle.dumps(light))               # the light result pickles
    assert hasattr(full['mixedlm_model_reml'], 'random_effects')
    assert np.isfinite(full['bic_with_fov']) and np.isfinite(full['aic_with_fov'])
    for col in ('delta_bic', 'lrt_pvalue', 'var_random_intercept_reml',
                'icc_reml', 'drift_slope'):
        assert light[col] == pytest.approx(full[col], rel=1e-12)


def test_cells_without_a_label_are_counted(slide):
    import batch_effect as be
    from data_loader import load_layer_into_spatialdata
    obs, counts, layers, norm_map = slide
    obs2 = obs.copy()
    obs2['tissue_annotations'] = obs2['tissue_annotations'].astype(object)
    first_fov = sorted(obs2['fov'].unique())[0]
    obs2.loc[obs2['fov'] == first_fov, 'tissue_annotations'] = ' '   # blank = missing
    obs2.iloc[-3:, obs2.columns.get_loc('tissue_annotations')] = np.nan
    sd = _fake_sdata(obs2, counts)
    load_layer_into_spatialdata(sd, 'none', norm_map)
    r = be.evaluate_batch_effect_single_layer(
        sd, 'none', 'synthetic', 'CosMx', n_boot_ci=0, code_version='test')
    n_first = int((obs['fov'] == first_fov).sum())
    assert r['n_cells_dropped_missing_labels'] == n_first + 3
    assert r['n_fovs_dropped'] == 1
    assert r['n_cells'] == len(obs) - n_first - 3
    assert r['n_fov'] == obs['fov'].nunique() - 1


def test_nested_design_writes_core_and_patient_shares():
    import batch_effect as be
    obs, counts = _synthetic_slide(n_fov=24, nested=True, seed=SEED + 7)
    sd = _fake_sdata(obs, counts)
    tbl = sd.tables['filtered']
    tbl.layers['none'] = counts.to_numpy().astype(np.float32)
    tbl.obs['rowsum64__none'] = counts.sum(axis=1).to_numpy()
    r = be.evaluate_batch_effect_single_layer(
        sd, 'none', 'synthetic-tma', 'CosMx', n_boot_ci=4, n_jobs=2,
        vc_column='patient', tissue_column='location', code_version='test')
    assert r['model_structure'] == 'fov_in_patient'
    assert r['fixed_effect_column'] == 'location'
    assert r['n_patients'] == 6 and r['n_fov'] == 24
    tau2, pat, sigma2 = (r['var_random_intercept_reml'], r['var_vc_reml'],
                         r['sigma2_reml'])
    total = tau2 + pat + sigma2
    assert r['icc_reml'] == pytest.approx(tau2 / total, rel=1e-12)
    assert r['icc_patient_reml'] == pytest.approx(pat / total, rel=1e-12)
    # nested: both sides of delta BIC are mixed models
    assert r['delta_bic'] == pytest.approx(r['lrt_statistic'] - math.log(r['n_cells']),
                                           abs=1e-4)
    expected_note = be.DRIFT_NOTE_TEXT if pat / tau2 > 0.1 else ''
    assert r['drift_note'] == expected_note
    re = r['random_effects_mixedlm_model_random_intercept']
    assert {'patient', 'patient_intercept', 'shrinkage', 'n_cells'} <= set(re.columns)
    assert len(re) == 24
    assert r['ci_method'] == 'bootstrap_cluster'
    assert r['n_boot_ok'] + r['n_boot_failed'] == 4
    draws = r['bootstrap_draws']
    assert list(draws.columns) == ['boot_idx', 'tau2', 'sigma2', 'group_var']
    assert len(draws) == 4
    if r['n_boot_ok'] == 4:
        assert draws['group_var'].notna().all()
        assert r['icc_ci_lower'] <= r['icc_ci_upper']
        assert r['icc_patient_ci_lower'] <= r['icc_patient_ci_upper']


# ============================================================================
# bootstrap_var_ci
# ============================================================================

def _boot_frame(seed=SEED):
    rng = np.random.default_rng(seed)
    parts = []
    for j in range(10):
        n_j = 40
        u = rng.normal(0, 0.3)
        parts.append(pd.DataFrame({
            'y': 1.0 + u + rng.normal(0, 0.5, n_j),
            'tissue': rng.choice(['a', 'b'], n_j),
            'fov_complete': f'FOV{j}',
        }))
    df = pd.concat(parts, ignore_index=True)
    df['tissue'] = df['tissue'].astype('category')
    return df


def test_bootstrap_preview_mode_skips_the_pool():
    out = bootstrap_var_ci(_boot_frame(), 'y ~ C(tissue)', 'fov_complete', n_boot=0)
    assert out['n_boot_ok'] == 0 and out['n_boot_failed'] == 0
    for key in ('var_ci_lower', 'var_ci_upper', 'icc_ci_lower', 'icc_ci_upper'):
        assert np.isnan(out[key])
    assert len(out['draws']) == 0


def test_bootstrap_returns_tau2_sigma2_and_the_share_interval():
    df = _boot_frame()
    out = bootstrap_var_ci(df, 'y ~ C(tissue)', 'fov_complete', n_boot=12,
                           n_jobs=2, seed=42)
    draws = out['draws']
    assert len(draws) == 12
    assert out['n_boot_ok'] + out['n_boot_failed'] == 12
    assert out['n_boot_ok'] >= 10
    ok = draws.dropna(subset=['tau2', 'sigma2'])
    assert draws['group_var'].isna().all()          # single design: no group variance
    assert out['var_ci_lower'] == pytest.approx(np.percentile(ok['tau2'], 2.5))
    assert out['var_ci_upper'] == pytest.approx(np.percentile(ok['tau2'], 97.5))
    share = ok['tau2'] / (ok['tau2'] + ok['sigma2'])
    assert out['icc_ci_lower'] == pytest.approx(np.percentile(share, 2.5))
    assert out['icc_ci_upper'] == pytest.approx(np.percentile(share, 97.5))
    # draw b is seeded with seed + b: a second call reproduces the draws
    again = bootstrap_var_ci(df, 'y ~ C(tissue)', 'fov_complete', n_boot=12,
                             n_jobs=1, seed=42)
    assert np.allclose(again['draws']['tau2'], draws['tau2'], equal_nan=True)


def test_bootstrap_worker_matches_a_direct_refit():
    import statsmodels.formula.api as smf
    df = _boot_frame()
    tau2, sigma2, group_var = helpers._bootstrap_refit_worker(
        (0, df, 'y ~ C(tissue)', 'fov_complete', 42, 'cluster', None, None))
    rng = np.random.default_rng(42)
    groups = list(df.groupby('fov_complete', observed=True).indices.items())
    picks = rng.choice(len(groups), size=len(groups), replace=True)
    parts = []
    for new_id, gi in enumerate(picks):
        part = df.iloc[groups[gi][1]].copy()
        part['_boot_group'] = new_id
        parts.append(part)
    boot = pd.concat(parts, ignore_index=True)
    fit = smf.mixedlm('y ~ C(tissue)', groups=boot['_boot_group'], data=boot,
                      re_formula='~1').fit(reml=True, **helpers.MELM_FIT_KWARGS)
    assert tau2 == pytest.approx(float(fit.cov_re.iloc[0, 0]), rel=1e-10)
    assert sigma2 == pytest.approx(float(fit.scale), rel=1e-10)
    assert np.isnan(group_var)


# ============================================================================
# The layer loop: one row per layer, failed layers included; checkpoints
# reused only on the same code version
# ============================================================================

def be_module():
    import batch_effect
    return batch_effect


def _fake_bootstrap(df, formula, group_col, n_boot=200, **kwargs):
    """Stands in for the pool in the layer-loop tests (the bootstrap itself is
    tested above)."""
    draws = pd.DataFrame({'boot_idx': range(n_boot), 'tau2': 0.04,
                          'sigma2': 0.16, 'group_var': np.nan})
    return {'var_ci_lower': 0.03, 'var_ci_upper': 0.05, 'icc_ci_lower': 0.15,
            'icc_ci_upper': 0.25, 'icc_patient_ci_lower': np.nan,
            'icc_patient_ci_upper': np.nan, 'n_boot_ok': n_boot,
            'n_boot_failed': 0, 'draws': draws}


def _run_pipeline(monkeypatch, slide, out_dir, norm_map, version='v-test-1',
                  n_boot_override=0, sdata=None, **kwargs):
    import batch_effect as be
    obs, counts = slide[0], slide[1]
    sd = sdata if sdata is not None else _fake_sdata(obs, counts)
    monkeypatch.setattr(be, 'load_spatialdata', lambda path: sd)
    monkeypatch.setattr(be, 'load_fov_from_metadata', lambda *a, **k: None)
    monkeypatch.setattr(be, 'load_tissue_annotations', lambda *a, **k: None)
    monkeypatch.setattr(be, 'discover_norm_layers', lambda path: dict(norm_map))
    monkeypatch.setattr(be, 'compute_drift_comparison', lambda *a, **k: None)
    monkeypatch.setattr(be, '_code_version', lambda: version)
    be.run_batch_effect_pipeline(
        zarr_path='unused.zarr', nextflow_output='unused', technology='CosMx',
        tissue_annotation_path='unused.csv', output_dir=str(out_dir),
        dataset_name='synthetic', n_boot_ci=n_boot_override, n_jobs=1, **kwargs)
    summary = pd.read_csv(os.path.join(out_dir, 'synthetic_batch_effect_summary.csv'),
                          dtype={'code_version': str})
    return summary


def test_pipeline_writes_one_row_per_layer_and_keeps_failed_layers(
        monkeypatch, slide, tmp_path, capsys):
    obs, counts, layers, norm_map = slide
    broken = tmp_path / 'demo_counts_areaNorm.csv'
    layers['none'].iloc[:-5].to_csv(broken)          # five cells missing
    nm = dict(norm_map, areaNorm=str(broken))
    out_dir = tmp_path / 'batch_effect'
    summary = _run_pipeline(monkeypatch, slide, out_dir, nm)
    assert list(summary['layer']) == sorted(nm)      # every layer of norm_map
    assert summary['fit_status'].notna().all()
    by = summary.set_index('layer')
    assert by.loc['areaNorm', 'fit_status'].startswith('failed: AssertionError:')
    assert np.isnan(by.loc['areaNorm', 'delta_bic'])
    assert by.loc['none', 'fit_status'] == 'fitted'
    assert by.loc['cp10k', 'fit_status'] == 'not_applicable_constant_library_size'
    assert by.loc['scTransform', 'response_class'] == 'pearson_residual'
    assert (summary['code_version'] == 'v-test-1').all()
    assert list(summary.columns[:3]) == ['layer', 'dataset', 'technology']
    printed = capsys.readouterr().out
    assert 'Layers, response class and fit status' in printed
    assert '1 of 4 layers failed' in printed

    ints = pd.read_csv(out_dir / 'synthetic_random_intercepts.csv')
    assert {'response_class', 'fit_status', 'n_cells', 'shrinkage'} <= set(ints.columns)
    assert set(ints['layer']) == {'none', 'cp10k', 'scTransform'}
    with open(out_dir / 'synthetic_batch_effect_models.pkl', 'rb') as fh:
        models = pickle.load(fh)
    assert set(models) == {'none', 'cp10k', 'scTransform'}
    assert isinstance(models['none']['mixedlm_model_reml'], dict)
    # no checkpoint for the failed layer, three files for the others
    ck = out_dir / 'checkpoints'
    assert not (ck / 'synthetic_areaNorm_summary.csv').exists()
    for name in ('none', 'cp10k', 'scTransform'):
        for suffix in ('summary.csv', 'random_intercepts.csv', 'model.pkl'):
            assert (ck / f'synthetic_{name}_{suffix}').exists()


def test_checkpoints_are_reused_only_on_the_same_code_version(
        monkeypatch, slide, tmp_path, capsys):
    obs, counts, layers, norm_map = slide
    nm = {'none': norm_map['none'], 'cp10k': norm_map['cp10k']}
    out_dir = tmp_path / 'batch_effect'
    first = _run_pipeline(monkeypatch, slide, out_dir, nm, version='v-test-1')
    capsys.readouterr()

    same = _run_pipeline(monkeypatch, slide, out_dir, nm, version='v-test-1')
    printed = capsys.readouterr().out
    assert printed.count('loading and skipping recomputation') == 2
    assert 'Fitting MELM' not in printed
    assert same.set_index('layer').loc['none', 'delta_bic'] == pytest.approx(
        first.set_index('layer').loc['none', 'delta_bic'])

    other = _run_pipeline(monkeypatch, slide, out_dir, nm, version='v-test-2')
    printed = capsys.readouterr().out
    assert printed.count('recomputing') == 2
    assert 'Fitting MELM (REML)' in printed
    assert (other['code_version'] == 'v-test-2').all()
    ck = pd.read_csv(out_dir / 'checkpoints' / 'synthetic_none_summary.csv',
                     dtype={'code_version': str})
    assert ck.loc[0, 'code_version'] == 'v-test-2'   # overwritten

    # a checkpoint without a version stamp is not reused
    ck.drop(columns=['code_version']).to_csv(
        out_dir / 'checkpoints' / 'synthetic_none_summary.csv', index=False)
    _run_pipeline(monkeypatch, slide, out_dir, nm, version='v-test-2')
    printed = capsys.readouterr().out
    assert printed.count('recomputing') == 1
    assert printed.count('loading and skipping recomputation') == 1

    # a preview checkpoint (no bootstrap) does not stand in for a run with intervals
    monkeypatch.setattr(be_module(), 'bootstrap_var_ci', _fake_bootstrap)
    boot = _run_pipeline(monkeypatch, slide, out_dir, {'none': nm['none']},
                         version='v-test-2', n_boot_override=3)
    printed = capsys.readouterr().out
    assert 'n_boot_ci 0, not 3' in printed and 'recomputing' in printed
    assert boot.loc[0, 'n_boot_ci'] == 3 and boot.loc[0, 'ci_method'] == 'bootstrap_cluster'
    _run_pipeline(monkeypatch, slide, out_dir, nm, version='v-test-2')
    printed = capsys.readouterr().out
    assert 'n_boot_ci 3, not 0' in printed            # and back: recomputed again

    # a truncated checkpoint (a job killed while writing) is recomputed
    pkl = out_dir / 'checkpoints' / 'synthetic_cp10k_model.pkl'
    pkl.write_bytes(pkl.read_bytes()[:20])
    again = _run_pipeline(monkeypatch, slide, out_dir, nm, version='v-test-2')
    printed = capsys.readouterr().out
    assert 'could not be read' in printed
    assert printed.count('loading and skipping recomputation') == 1
    assert list(again['layer']) == ['cp10k', 'none']
    assert not list((out_dir / 'checkpoints').glob('*.tmp'))


def test_cell_overview_carries_the_ids_of_the_annotation_and_niche_tables(
        monkeypatch, slide, tmp_path):
    """The overview holds one row per cell (below 50,000 cells) with the obs
    index as cell_ID, first; the other columns are read by name."""
    obs, counts, layers, norm_map = slide
    rng = np.random.default_rng(SEED)
    sd = _fake_sdata(obs, counts)
    tbl = sd.tables['filtered']
    tbl.obs['x_global_um'] = rng.uniform(0.0, 4000.0, tbl.n_obs)
    tbl.obs['y_global_um'] = rng.uniform(0.0, 3000.0, tbl.n_obs)
    out_dir = tmp_path / 'batch_effect'
    _run_pipeline(monkeypatch, slide, out_dir, {'none': norm_map['none']}, sdata=sd)

    ov = pd.read_csv(out_dir / 'synthetic_cell_overview.csv', dtype={'cell_ID': str})
    assert list(ov.columns) == ['cell_ID', 'x', 'y', 'tissue', 'fov', 'library_size']
    assert list(ov['cell_ID']) == list(obs.index)
    by_id = ov.set_index('cell_ID')
    assert np.allclose(by_id['x'], tbl.obs.loc[by_id.index, 'x_global_um'])
    assert np.allclose(by_id['y'], tbl.obs.loc[by_id.index, 'y_global_um'])
    assert (by_id['tissue'] == obs.loc[by_id.index, 'tissue_annotations']).all()
    assert (by_id['fov'] == obs.loc[by_id.index, 'fov']).all()
    assert np.allclose(by_id['library_size'], counts.loc[by_id.index].sum(axis=1))

    # an annotation table keyed by its index, as run_insitutype.R writes it, and
    # a niche label table with a cell_ID column, as niche_identification.py
    # writes it, both match every cell of the overview
    labels = pd.Series(np.where(rng.random(len(obs)) < 0.5, 'T cell', 'tumour'),
                       index=obs.index)
    labels.to_frame('sup.clust').to_csv(tmp_path / '0.75_HVG_none_annotation.csv')
    annotation = pd.read_csv(tmp_path / '0.75_HVG_none_annotation.csv', index_col=0)
    annotation.index = annotation.index.astype(str)
    assert annotation['sup.clust'].reindex(ov['cell_ID']).notna().all()
    pd.DataFrame({'cell_ID': obs.index, 'niche': rng.integers(0, 4, len(obs))}).to_csv(
        tmp_path / 'synthetic_niche_labels_none_lambda0.2_res0.5.csv', index=False)
    niches = pd.read_csv(tmp_path / 'synthetic_niche_labels_none_lambda0.2_res0.5.csv',
                         dtype={'cell_ID': str})
    assert len(ov.merge(niches, on='cell_ID', how='inner')) == len(ov)

    # the report's readers take the columns by name
    import generate_report as gr
    assert gr.plot_cell_overview(ov) is not None
    table, _ = gr.build_diagnostics_table(ov)
    assert 'Cells plotted' in table


def test_code_version_is_the_git_hash_or_the_module_constant():
    import re
    import batch_effect as be
    version = be._code_version()
    assert version == be.BATCH_EFFECT_VERSION or re.fullmatch(r'[0-9a-f]{7,40}', version)
    assert re.fullmatch(r'\d{4}-\d{2}-\d{2}', be.BATCH_EFFECT_VERSION)


# ============================================================================
# The report generator reads the layer classes
# ============================================================================

@pytest.fixture()
def report_run(monkeypatch, slide, tmp_path):
    """A results folder with a fitted library-size layer, a constant layer, a
    residual layer and a failed layer."""
    obs, counts, layers, norm_map = slide
    broken = tmp_path / 'demo_counts_areaNorm.csv'
    layers['none'].iloc[:-5].to_csv(broken)
    nm = dict(norm_map, areaNorm=str(broken))
    summary = _run_pipeline(monkeypatch, slide, tmp_path / 'batch_effect', nm)
    return tmp_path, summary


def test_report_metrics_follow_the_layer_classes(report_run):
    import generate_report as gr
    results_dir, summary = report_run
    metrics, inputs = gr.collect_run_metrics(str(results_dir))
    assert inputs['batch_effect']['found']
    by = summary.set_index('layer')

    def value(metric, layer):
        sel = metrics[(metrics['metric'] == metric) & (metrics['layer'] == layer)]
        return float(sel['value'].iloc[0]) if len(sel) else None

    assert value('response_class', 'none') == gr.RESPONSE_CLASS_CODES['library_size']
    assert value('response_class', 'scTransform') == gr.RESPONSE_CLASS_CODES['pearson_residual']
    assert value('response_class', 'cp10k') == gr.RESPONSE_CLASS_CODES['constant_sum']
    assert value('fit_status', 'none') == gr.FIT_STATUS_CODES['fitted']
    assert value('fit_status', 'cp10k') == \
        gr.FIT_STATUS_CODES['not_applicable_constant_library_size']
    assert value('fit_status', 'areaNorm') == gr.FIT_STATUS_CODES['failed']
    # delta BIC, LRT p and the share only for the fitted layers
    for metric in ('delta_bic', 'lrt_p', 'icc_reml', 'shrinkage_factor'):
        assert set(metrics.loc[metrics['metric'] == metric, 'layer']) == \
            {'none', 'scTransform'}, metric
    assert value('icc_reml', 'scTransform') == pytest.approx(by.loc['scTransform', 'icc_reml'])
    # read from the row, not recomputed
    assert value('bias_shift_pct', 'none') == pytest.approx(by.loc['none', 'bias_shift_pct'])
    assert value('n_fov', 'none') == by.loc['none', 'n_fov']
    assert 'response_degenerate' not in set(metrics['metric'])
    assert list(metrics.columns[:7]) == ['dataset', 'platform', 'layer', 'transformation',
                                         'hvg_fraction', 'metric', 'value'] \
        or set(gr.REFERENCE_COLUMNS) - {'bistro_commit', 'cohort_date'} <= set(metrics.columns)


def test_report_block2_groups_the_layers_by_class(report_run):
    import matplotlib.pyplot as plt
    import generate_report as gr
    results_dir, summary = report_run
    metrics, inputs = gr.collect_run_metrics(str(results_dir))
    bands = gr.load_bands()
    assert 'library_size_layers' not in bands and 'response_classes' in bands
    assert '(n_fov - 1)' in bands['fov_drift']['bias_shift_formula']
    rows, fig, parts, status = gr._block_residual_fov(metrics, inputs, None, 'no reference', bands)
    html = parts['finding'] + parts['details'] + ' '.join(parts['warnings'])
    assert status == 'computed'
    band = {r['quantity']: r['band'] for r in rows}
    assert band['delta_bic[none]'] == 'raw counts (reference of the comparison)'
    assert band['icc_reml[scTransform]'] == 'not banded (per-cell mean residual)'
    assert band['delta_bic[scTransform]'] == 'not banded (per-cell mean residual)'
    assert band['delta_bic[cp10k]'] == gr.CONSTANT_LAYER_LABEL == \
        'no variability between FOVs (constant library size)'
    assert not any('applicable' in str(r['band']).lower() for r in rows)
    assert band['delta_bic[areaNorm]'] == 'not fitted'
    assert 'per-cell mean residual' in html and 'Not fitted' in html
    assert len(fig.axes) == 2                      # two panels, never two scales on one axis
    # the constant layer is a grey row of the library-size panel, below its bars
    top = fig.axes[0]
    ticks = dict(zip([t.get_text() for t in top.get_yticklabels()], top.get_yticks()))
    assert set(ticks) == {'none', 'cp10k'}
    assert ticks['cp10k'] > ticks['none']          # inverted axis: further down
    assert _grey_bands(top) == 1
    assert 'Grey rows (cp10k)' in html
    assert gr.NO_VARIABILITY_LABEL in _figure_texts(fig)
    assert 'applicable' not in ' '.join(_figure_texts(fig)).lower()
    assert 'applicable' not in html.lower()
    plt.close(fig)

    rows1, fig1, parts1, status1 = gr._block_fov_drift(metrics, inputs, None, 'no reference', bands)
    html1 = parts1['details'] + ' '.join(parts1['warnings'])
    assert status1 == 'computed' and 'shrinkage factor at the median FOV' in html1
    shift = [r for r in rows1 if r['quantity'] == 'bias_shift_pct[none]'][0]
    assert shift['dataset_value'] == pytest.approx(
        summary.set_index('layer').loc['none', 'bias_shift_pct'])
    plt.close(fig1)


def _grey_bands(ax):
    """Number of patches of an axes in the colour of the grey rows."""
    import matplotlib.colors as mcolors
    import generate_report as gr
    return sum(mcolors.to_hex(p.get_facecolor()) == gr.NO_VARIABILITY_COLOR.lower()
               for p in ax.patches)


def _figure_texts(fig):
    import matplotlib.text as mtext
    return [t.get_text() for t in fig.findobj(mtext.Text)]


def test_report_section_plots_list_the_constant_layers_as_grey_rows(report_run):
    import matplotlib.pyplot as plt
    import generate_report as gr
    results_dir, summary = report_run
    constant = gr.constant_layers(summary)
    assert constant == ['cp10k']
    ints = pd.read_csv(results_dir / 'batch_effect' / 'synthetic_random_intercepts.csv')
    assert gr._library_size_layers(ints) == ['none']
    fig = gr.plot_drift_and_sd(ints, constant=constant)
    sd_ax = fig.axes[1]
    assert [t.get_text() for t in sd_ax.get_yticklabels()] == ['none', 'cp10k']
    assert _grey_bands(sd_ax) == 1
    import matplotlib.colors as mcolors
    widest = max(p.get_width() for p in sd_ax.patches
                 if mcolors.to_hex(p.get_facecolor()) != gr.NO_VARIABILITY_COLOR.lower())
    assert sd_ax.get_xlim()[1] <= 1.2 * widest     # the grey rows do not widen the axis
    assert gr.NO_VARIABILITY_LABEL in _figure_texts(fig)
    plt.close(fig)
    fig = gr.plot_drift_and_sd(ints)               # no constant layer named: no grey row, no key
    assert _grey_bands(fig.axes[1]) == 0
    assert gr.NO_VARIABILITY_LABEL not in _figure_texts(fig)
    plt.close(fig)
    sentence = gr.no_variability_sentence(constant)
    assert sentence.startswith('Grey rows (cp10k): ') and 'applicable' not in sentence


def test_report_summary_table_prints_the_label_of_the_constant_layers(report_run):
    import generate_report as gr
    results_dir, summary = report_run
    stored = summary.set_index('layer')['fit_status'].copy()
    table = gr.summary_table_for_display(summary)
    assert list(table.columns) == [c for c in gr.SUMMARY_TABLE_COLUMNS
                                   if c in summary.columns]
    shown = table.set_index('layer')['fit_status']
    assert shown['cp10k'] == gr.CONSTANT_LAYER_LABEL
    assert shown['none'] == 'fitted'
    assert shown['areaNorm'].startswith('failed: AssertionError:')
    # the summary keeps the status code that the aggregation reads
    assert summary.set_index('layer')['fit_status'].equals(stored)
    assert stored['cp10k'] == gr.FIT_STATUS_CONSTANT
    html = table.round(4).to_html(index=False, border=0, na_rep='')
    assert gr.CONSTANT_LAYER_LABEL in html and 'applicable' not in html.lower()
    # the fit_status column is wide enough for the label on one line
    k = list(table.columns).index('fit_status') + 1
    css = gr.summary_table_css(table)
    assert f'td:nth-child({k})' in css and f'th:nth-child({k})' in css
    assert f'width: {gr.STATUS_LABEL_WIDTH}' in css
    assert 'applicable' not in css
    assert gr.summary_table_css(table[table['fit_status'] != gr.CONSTANT_LAYER_LABEL]) == ''
    # the long metrics table keeps the numeric code
    metrics, _ = gr.collect_run_metrics(str(results_dir))
    code = metrics[(metrics['metric'] == 'fit_status') & (metrics['layer'] == 'cp10k')]
    assert float(code['value'].iloc[0]) == gr.FIT_STATUS_CODES[gr.FIT_STATUS_CONSTANT]


def test_report_classes_of_a_summary_without_the_gate_columns():
    import generate_report as gr
    old = pd.DataFrame({
        'layer': ['none', 'cp10k', 'scTransform'],
        'delta_bic': [120.0, -15.2, 900.0],
        'response_is_library_size': [True, True, False],
        'response_degenerate': [False, True, False],
    })
    cls = gr.layer_classes(old).set_index('layer')
    assert cls.loc['none', 'response_class'] == 'library_size'
    assert cls.loc['cp10k', 'response_class'] == 'constant_sum'
    assert cls.loc['cp10k', 'fit_status'] == 'not_applicable_constant_library_size'
    assert not cls.loc['cp10k', 'fitted']
    assert cls.loc['scTransform', 'response_class'] == 'pearson_residual'
    assert cls.loc['scTransform', 'fitted']


# ============================================================================
# FOV order
# ============================================================================

def _order_file(folder, obs, drop=None, repeat=False):
    """A FOV order file whose order differs from the order of the identifiers."""
    fovs = np.sort(obs['fov'].unique())
    rng = np.random.default_rng(SEED + 7)
    order = rng.permutation(len(fovs)) * 10 + 3
    table = pd.DataFrame({'fov': fovs, 'order': order})
    if drop is not None:
        table = table[table['fov'] != drop]
    if repeat:
        table.loc[table.index[1], 'order'] = table['order'].iloc[0]
    path = folder / 'fov_order.csv'
    table.to_csv(path, index=False)
    return str(path), pd.Series(order, index=fovs)


def test_drift_is_computed_along_the_fov_order(slide, results, tmp_path):
    import batch_effect as be
    from data_loader import load_layer_into_spatialdata
    from scipy.stats import linregress
    obs, counts, layers, norm_map = slide
    path, order = _order_file(tmp_path, obs)
    sd = _fake_sdata(obs, counts)
    load_layer_into_spatialdata(sd, 'none', norm_map)
    r = be.evaluate_batch_effect_single_layer(
        sd, 'none', 'synthetic', 'CosMx', n_boot_ci=0, code_version='test',
        fov_order=be.read_fov_order(path))
    re_df = r['random_effects_mixedlm_model_random_intercept'].set_index('fov')
    base = results['none']
    base_re = base['random_effects_mixedlm_model_random_intercept'].set_index('fov')

    # the index is the rank of the FOV in the order, 0 to J - 1
    rank = (order.rank() - 1).astype(int)
    assert list(re_df.columns[:1]) == ['fov_index']
    assert (re_df['fov_index'] == rank.reindex(re_df.index)).all()
    assert sorted(re_df['fov_index']) == list(range(len(order)))
    assert not (re_df['fov_index'].to_numpy() == np.argsort(np.argsort(re_df.index))).all()

    # the drift is the regression of u_j on that index
    fit = linregress(re_df['fov_index'].to_numpy(dtype=float),
                     re_df['random_intercept'].to_numpy(dtype=float))
    assert r['drift_slope'] == pytest.approx(fit.slope, rel=1e-12)
    assert r['drift_pearson_r'] == pytest.approx(fit.rvalue, rel=1e-12)
    assert r['drift_pearson_p'] == pytest.approx(fit.pvalue, rel=1e-12)
    assert r['bias_shift_pct'] == pytest.approx(
        100.0 * (math.exp((len(order) - 1) * abs(fit.slope)) - 1.0), rel=1e-12)
    assert r['drift_axis'] == 'rank'
    assert r['drift_slope'] != pytest.approx(base['drift_slope'], rel=1e-3)

    # the fits, the intercepts and the regression on the identifier are the same
    for key in ('var_random_intercept_reml', 'sigma2_reml', 'icc_reml',
                'lrt_statistic', 'delta_bic'):
        assert r[key] == base[key]
    for key in ('drift_slope_fovid', 'drift_pearson_r_fovid', 'drift_pearson_p_fovid'):
        assert r[key] == pytest.approx(base[key], rel=1e-12)
    assert 'fov_index' not in base_re.columns
    pd.testing.assert_frame_equal(re_df.drop(columns='fov_index'), base_re)


def test_fov_index_without_an_order_is_the_rank_of_the_identifier(results):
    import batch_effect as be
    from scipy.stats import linregress
    r = results['none']
    re_df = r['random_effects_mixedlm_model_random_intercept'].sort_values('fov')
    fit = linregress(np.arange(len(re_df), dtype=float),
                     re_df['random_intercept'].to_numpy(dtype=float))
    assert r['drift_slope'] == fit.slope and r['drift_pearson_p'] == fit.pvalue
    index = be.fov_index_of([14, 5, 8, 5])
    assert list(index.index) == [5, 8, 14] and list(index) == [0, 1, 2]


def test_pipeline_tables_carry_the_index_only_with_an_order(
        monkeypatch, slide, tmp_path, capsys):
    obs, counts, layers, norm_map = slide
    nm = {'none': norm_map['none'], 'cp10k': norm_map['cp10k']}
    plain_dir, order_dir = tmp_path / 'plain', tmp_path / 'ordered'
    plain = _run_pipeline(monkeypatch, slide, plain_dir, nm)
    path, order = _order_file(tmp_path, obs)
    ordered = _run_pipeline(monkeypatch, slide, order_dir, nm, fov_order_path=path)
    rank = (order.rank() - 1).astype(int)

    for name in ('synthetic_random_intercepts.csv', 'synthetic_fov_summary.csv'):
        without = pd.read_csv(plain_dir / name)
        with_order = pd.read_csv(order_dir / name)
        assert 'fov_index' not in without.columns
        assert list(with_order.columns[:2]) == ['fov', 'fov_index']
        assert (with_order['fov_index'] == with_order['fov'].map(rank)).all()
        pd.testing.assert_frame_equal(with_order.drop(columns='fov_index'), without)

    # the summary differs in the drift along the index and in nothing else
    along_index = ['drift_pearson_r', 'drift_pearson_p', 'drift_slope',
                   'drift_slope_se', 'bias_shift_pct']
    pd.testing.assert_frame_equal(ordered.drop(columns=along_index),
                                  plain.drop(columns=along_index))
    by_p, by_o = plain.set_index('layer'), ordered.set_index('layer')
    assert by_o.loc['none', 'drift_slope'] != pytest.approx(
        by_p.loc['none', 'drift_slope'], rel=1e-3)
    assert list(plain.columns) == list(ordered.columns)

    # a checkpoint written with another FOV index is not reused
    capsys.readouterr()
    _run_pipeline(monkeypatch, slide, plain_dir, nm, fov_order_path=path)
    printed = capsys.readouterr().out
    assert printed.count('another FOV index') == 2
    _run_pipeline(monkeypatch, slide, plain_dir, nm, fov_order_path=path)
    printed = capsys.readouterr().out
    assert printed.count('loading and skipping recomputation') == 2


def test_a_fov_without_an_order_stops_the_stage(monkeypatch, slide, tmp_path):
    obs, counts, layers, norm_map = slide
    nm = {'none': norm_map['none']}
    path, _ = _order_file(tmp_path, obs, drop=int(obs['fov'].iloc[0]))
    with pytest.raises(ValueError, match='1 of 12 FOVs have no order'):
        _run_pipeline(monkeypatch, slide, tmp_path / 'out', nm, fov_order_path=path)
    assert not (tmp_path / 'out' / 'synthetic_batch_effect_summary.csv').exists()
    assert not (tmp_path / 'out' / 'synthetic_fov_summary.csv').exists()

    path, _ = _order_file(tmp_path, obs, repeat=True)
    with pytest.raises(ValueError, match='share their order'):
        _run_pipeline(monkeypatch, slide, tmp_path / 'out', nm, fov_order_path=path)

    (tmp_path / 'no_columns.csv').write_text('FOV,Order\n5,1\n')
    import batch_effect as be
    with pytest.raises(ValueError, match='columns fov and order'):
        be.read_fov_order(str(tmp_path / 'no_columns.csv'))


def test_report_plots_follow_the_index_of_the_table():
    import generate_report as gr
    table = pd.DataFrame({'fov': [11, 5, 8], 'random_intercept': [0.2, 0.0, -0.1]})
    rows, index = gr._by_fov_index(table)
    assert list(rows['fov']) == [5, 8, 11] and list(index) == [0.0, 1.0, 2.0]
    table['fov_index'] = [0, 2, 1]
    rows, index = gr._by_fov_index(table)
    assert list(rows['fov']) == [11, 8, 5] and list(index) == [0.0, 1.0, 2.0]


def test_one_optimizer_setting_for_every_fit_of_the_stage():
    import batch_effect as be
    assert be.MELM_FIT_KWARGS is helpers.MELM_FIT_KWARGS
    assert helpers.MELM_FIT_KWARGS == dict(method=['powell'], maxiter=200,
                                           xtol=1e-10, ftol=1e-14)
