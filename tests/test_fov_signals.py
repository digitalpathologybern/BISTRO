"""
Tests of the quality-control signal diagnostic per field of view (FOV) of
the batch-effect stage: the columns of each signal, the mixed model on a
per-cell signal, the FOV-level regression, the assignment fraction, and the
files the stage writes with the diagnostic on and off.

Everything runs in process on synthetic data, without network access:

    python -m pytest tests/test_fov_signals.py
"""
import filecmp
import math
import os
import types

import numpy as np
import pandas as pd
import pytest
import statsmodels.formula.api as smf
from scipy import sparse
from scipy.stats import false_discovery_control

import batch_effect as be
from helpers import MELM_FIT_KWARGS

SEED = 20261111
SIGNAL_CONFIG = {
    'negative_column': 'total_counts_Negative',
    'system_column': 'total_counts_System',
    'area_column': 'area_um2',
    'intensity_columns': ['mean_dapi'],
    'transcript_file': '', 'transcript_fov_column': '',
    'transcript_cell_column': '',
    'unassigned_fraction_column': 'unassigned_fraction',
}


def _slide(n_fov=14, seed=SEED):
    """Cells in FOVs with a tissue factor and a FOV effect u on log library
    size. mean_dapi carries 0.8 u, total_counts_Negative none, and
    total_counts_System is zero in every cell."""
    rng = np.random.default_rng(seed)
    parts = []
    for j in range(n_fov):
        n_j = int(rng.integers(70, 130))
        u = rng.normal(0.0, math.sqrt(0.05)) - 0.02 * j
        p_tumour = 0.2 + 0.6 * j / (n_fov - 1)
        tissue = rng.choice(['stroma', 'tumour', 'immune'], size=n_j,
                            p=[(1 - p_tumour) * 0.7, p_tumour, (1 - p_tumour) * 0.3])
        effect = pd.Series(tissue).map({'stroma': 0.0, 'tumour': 0.4, 'immune': -0.3})
        parts.append(pd.DataFrame({
            'fov': 2 * j + 3,
            'tissue_annotations': tissue,
            'u_true': u,
            'log_l': 5.5 + effect.to_numpy() + u + rng.normal(0.0, 0.4, n_j),
            'mean_dapi': np.exp(6.0 + 0.8 * u + rng.normal(0.0, 0.2, n_j)),
            'total_counts_Negative': rng.poisson(4.0, n_j).astype(float),
            'total_counts_System': 0.0,
            'area_um2': rng.lognormal(math.log(50.0), 0.3, n_j),
            'unassigned_fraction': 1.0 / (1.0 + math.exp(-(-1.5 + rng.normal(0.0, 0.3)))),
        }))
    obs = pd.concat(parts, ignore_index=True)
    obs.index = [f'c_{i}' for i in range(len(obs))]
    gene_p = rng.dirichlet(np.ones(30))
    counts = rng.poisson(np.exp(obs['log_l'].to_numpy())[:, None] * gene_p[None, :])
    counts = counts.astype(np.float64)
    counts[counts.sum(axis=1) == 0, 0] = 1.0
    return obs, pd.DataFrame(counts, index=obs.index,
                             columns=[f'g{k}' for k in range(30)])


@pytest.fixture(scope='module')
def slide(tmp_path_factory):
    obs, counts = _slide()
    path = tmp_path_factory.mktemp('run') / 'demo_counts_none.csv'
    counts.to_csv(path)
    return obs, counts, {'none': str(path)}


def _run(monkeypatch, slide, out_dir, **kwargs):
    import anndata as ad
    obs, counts, norm_map = slide
    adata = ad.AnnData(X=sparse.csr_matrix(counts.to_numpy()),
                       obs=obs.drop(columns=['u_true', 'log_l']).copy())
    adata.var_names = list(counts.columns)
    sd = types.SimpleNamespace(tables={'filtered': adata})
    monkeypatch.setattr(be, 'load_spatialdata', lambda path: sd)
    monkeypatch.setattr(be, 'load_fov_from_metadata', lambda *a, **k: None)
    monkeypatch.setattr(be, 'load_tissue_annotations', lambda *a, **k: None)
    monkeypatch.setattr(be, 'discover_norm_layers', lambda path: dict(norm_map))
    monkeypatch.setattr(be, 'compute_drift_comparison', lambda *a, **k: None)
    monkeypatch.setattr(be, '_code_version', lambda: 'v-test')
    be.run_batch_effect_pipeline(
        zarr_path='unused.zarr', nextflow_output='unused', technology='CosMx',
        tissue_annotation_path='unused.csv', output_dir=str(out_dir),
        dataset_name='synthetic', n_boot_ci=0, n_jobs=1, **kwargs)


# ============================================================================
# Columns of the signals
# ============================================================================

def test_a_signal_without_a_column_is_skipped_with_a_warning_that_names_it(capsys):
    signals = be.resolve_signal_columns(
        ['total_counts_Negative', 'area_um2'], negative_column='total_counts_Negative',
        system_column='total_counts_System', area_column='', intensity_columns=[])
    out = capsys.readouterr().out
    assert [s['signal'] for s in signals] == ['negative']
    assert "column 'total_counts_System' of the system signal is not in obs" in out
    assert "params.fovSignals.systemColumn" in out
    assert "no column for the intensity signal (set params.fovSignals.intensityColumns)" in out
    assert "no column for the area signal (set params.fovSignals.areaColumn)" in out


def test_signals_take_their_transform_and_name():
    signals = be.resolve_signal_columns(
        ['n', 's', 'a', 'Mean.DAPI'], negative_column='n', system_column='s',
        area_column='a', intensity_columns=['Mean.DAPI'])
    assert [(s['signal'], s['column'], s['transform']) for s in signals] == [
        ('negative', 'n', 'log1p'), ('system', 's', 'log1p'),
        ('intensity_Mean.DAPI', 'Mean.DAPI', 'log1p'), ('area', 'a', 'log')]


# ============================================================================
# The mixed model on a per-cell signal
# ============================================================================

def test_signal_fit_is_the_mixed_model_of_the_stage(slide):
    obs = slide[0]
    frame = obs[['tissue_annotations', 'fov']].copy()
    frame['y'] = np.log1p(obs['mean_dapi'].to_numpy())
    row, u = be.fit_signal_melm(frame)

    d = frame.rename(columns={'tissue_annotations': 'tissue'}).copy()
    d['g'] = 'FOV' + d['fov'].astype(str)
    ols = smf.ols('y ~ C(tissue)', d).fit()
    ml = smf.mixedlm('y ~ C(tissue)', d, groups=d['g']).fit(reml=False, **MELM_FIT_KWARGS)
    reml = smf.mixedlm('y ~ C(tissue)', d, groups=d['g']).fit(reml=True, **MELM_FIT_KWARGS)
    assert row['status'] == 'fitted'
    assert row['n_cells'] == len(obs) and row['n_fov'] == obs['fov'].nunique()
    assert row['var_random_intercept_reml'] == pytest.approx(float(reml.cov_re.iloc[0, 0]), rel=1e-10)
    assert row['sigma2_reml'] == pytest.approx(float(reml.scale), rel=1e-10)
    assert row['lrt_statistic'] == pytest.approx(2 * (ml.llf - ols.llf), rel=1e-10)
    assert row['delta_bic'] == pytest.approx(row['lrt_statistic'] - math.log(len(obs)), rel=1e-8)
    expected = pd.Series({int(k[3:]): float(v['Group']) for k, v in reml.random_effects.items()})
    assert np.allclose(u.to_numpy(), expected.sort_index().to_numpy(), atol=1e-12)
    assert list(u.index) == sorted(obs['fov'].unique())


def test_a_signal_without_counts_is_not_available(slide):
    obs = slide[0]
    frame = obs[['tissue_annotations', 'fov']].copy()
    frame['y'] = np.nan
    row, u = be.fit_signal_melm(frame)
    assert row['status'] == 'not_available' and u is None


def test_nested_signal_fit_returns_one_intercept_per_fov(slide):
    obs = slide[0].copy()
    order = {f: i for i, f in enumerate(sorted(obs['fov'].unique()))}
    patient = obs['fov'].map(order) % 5
    obs['patient'] = 'P' + patient.astype(str)
    frame = obs[['tissue_annotations', 'fov', 'patient']].copy()
    frame['y'] = np.log1p(obs['mean_dapi'].to_numpy()) + 0.15 * patient.to_numpy()
    row, u = be.fit_signal_melm(frame, vc_column='patient')
    assert row['status'] == 'fitted'
    assert len(u) == obs['fov'].nunique()
    assert np.isfinite(row['var_random_intercept_reml'])


def test_drift_follows_the_fov_index_and_the_order(slide):
    fovs = np.array(sorted(slide[0]['fov'].unique()))
    values = pd.Series(np.linspace(1.0, -1.0, len(fovs)), index=fovs)
    by_id = be.signal_drift(values)
    assert by_id['drift_pearson_r'] == pytest.approx(-1.0)
    assert by_id['drift_slope'] == pytest.approx(-2.0 / (len(fovs) - 1))
    assert by_id['drift_slope_fovid'] == pytest.approx(-1.0 / (len(fovs) - 1))
    reverse = pd.Series(np.arange(len(fovs))[::-1].astype(float), index=fovs)
    by_order = be.signal_drift(values, fov_order=reverse)
    assert by_order['drift_pearson_r'] == pytest.approx(1.0)
    assert by_order['drift_pearson_r_fovid'] == pytest.approx(-1.0)


# ============================================================================
# FOV-level signals
# ============================================================================

def test_fov_level_fit_is_ols_on_the_index_given_the_composition(slide):
    obs = slide[0]
    table = be.compute_fov_signal_table(obs, [], assigned=None)
    comp = [c for c in table.columns if c.startswith('tissue_frac[')]
    assert len(comp) == 3
    assert np.allclose(table[comp].sum(axis=1), 1.0)
    assert table['n_cells'].sum() == len(obs)
    assert list(table['fov_rank']) == list(range(len(table)))
    table['z'] = np.log(table['n_cells'])
    ls = pd.Series(obs.groupby('fov')['u_true'].first())
    row, residuals = be.fit_fov_level_signal(table, 'z', ls)

    reference = max(comp, key=lambda c: table[c].sum())
    cov = [c for c in comp if c != reference]
    X = np.column_stack([np.ones(len(table)), table['fov_rank']] + [table[c] for c in cov])
    beta = np.linalg.lstsq(X, table['z'].to_numpy(), rcond=None)[0]
    assert row['status'] == 'fitted'
    assert row['n_tissue_levels'] == 3 and row['n_fov'] == len(table)
    assert row['drift_slope'] == pytest.approx(beta[1], rel=1e-9)
    assert -1.0 <= row['drift_pearson_r'] <= 1.0
    assert -1.0 <= row['cross_signal_r'] <= 1.0
    assert row['cross_signal_n_fov'] == len(table)
    assert len(residuals) == len(table)


def test_fov_level_fit_needs_k_plus_three_fovs(slide):
    obs = slide[0]
    few = obs[obs['fov'].isin(sorted(obs['fov'].unique())[:5])]
    table = be.compute_fov_signal_table(few, [])
    table['z'] = np.log(table['n_cells'])
    row, residuals = be.fit_fov_level_signal(table, 'z')
    assert row['status'] == 'not_estimable' and residuals is None
    assert 'fewer than K + 3' in row['note']


def test_bh_adjust_matches_scipy_and_keeps_missing_values():
    p = np.array([0.01, 0.04, np.nan, 0.03, 0.5])
    adjusted = be.bh_adjust(p)
    assert np.isnan(adjusted[2])
    assert np.allclose(adjusted[[0, 1, 3, 4]], false_discovery_control(p[[0, 1, 3, 4]]))


# ============================================================================
# Assignment fraction
# ============================================================================

def test_assignment_fraction_from_a_transcript_table(slide, tmp_path):
    obs = slide[0]
    fovs = sorted(obs['fov'].unique())
    rows = []
    for k, f in enumerate(fovs[:-1]):
        rows += [(f, 'c1')] * (10 + k) + [(f, '0')] * 5 + [(f, 'UNASSIGNED')] * 3 + [(f, '')] * 2
    rows += [(9999, 'c1')] * 4
    path = tmp_path / 'tx.csv'
    pd.DataFrame(rows, columns=['fov', 'cell_ID']).to_csv(path, index=False)
    fraction, source = be.assignment_fraction_per_fov(
        obs, transcript_file=str(path), transcript_fov_column='fov',
        transcript_cell_column='cell_ID')
    assert source == 'transcript table tx.csv'
    assert list(fraction.index) == fovs
    assert fraction.iloc[0] == pytest.approx(10 / 20)
    assert fraction.iloc[3] == pytest.approx(13 / 23)
    assert np.isnan(fraction.iloc[-1])


def test_assignment_fraction_from_the_obs_column_and_its_warnings(slide, capsys):
    obs = slide[0]
    fraction, source = be.assignment_fraction_per_fov(
        obs, unassigned_fraction_column='unassigned_fraction')
    expected = 1.0 - obs.groupby('fov')['unassigned_fraction'].mean()
    assert source == 'obs column unassigned_fraction'
    assert np.allclose(fraction.to_numpy(), expected.to_numpy())
    assert be.assignment_fraction_per_fov(obs)[0] is None
    assert "no transcript table and no column for the assignment signal" in capsys.readouterr().out
    assert be.assignment_fraction_per_fov(obs, transcript_file='x.csv')[0] is None
    out = capsys.readouterr().out
    assert "params.fovSignals.transcriptFovColumn" in out
    assert "params.fovSignals.transcriptCellColumn" in out


# ============================================================================
# The stage with the diagnostic off and on
# ============================================================================

def test_stage_files_are_identical_with_the_diagnostic_off_and_on(monkeypatch, slide, tmp_path):
    off, on = tmp_path / 'off', tmp_path / 'on'
    _run(monkeypatch, slide, off)
    _run(monkeypatch, slide, on, fov_signals=dict(SIGNAL_CONFIG))
    signal_files = {'synthetic_fov_signals.csv', 'synthetic_signal_drift_summary.csv',
                    'synthetic_signal_intercepts.csv'}
    files_off = {f for f in os.listdir(off) if os.path.isfile(off / f)}
    files_on = {f for f in os.listdir(on) if os.path.isfile(on / f)}
    assert not files_off & signal_files
    assert files_on == files_off | signal_files
    for name in sorted(files_off):
        assert filecmp.cmp(off / name, on / name, shallow=False), name


def test_stage_writes_the_signal_tables(monkeypatch, slide, tmp_path):
    obs = slide[0]
    _run(monkeypatch, slide, tmp_path, fov_signals=dict(SIGNAL_CONFIG))
    summary = pd.read_csv(tmp_path / 'synthetic_signal_drift_summary.csv').set_index('signal')
    table = pd.read_csv(tmp_path / 'synthetic_fov_signals.csv')
    series = pd.read_csv(tmp_path / 'synthetic_signal_intercepts.csv')
    library = pd.read_csv(tmp_path / 'synthetic_random_intercepts.csv')

    assert list(summary.index) == ['negative', 'system', 'intensity_mean_dapi', 'area',
                                   'density', 'assignment']
    assert list(summary.columns) == [c for c in be.SIGNAL_SUMMARY_COLUMNS if c != 'signal']
    assert summary.loc['system', 'status'] == 'not_available'
    assert (summary.drop(index='system')['status'] == 'fitted').all()
    assert list(summary['signal_kind']) == ['per_cell'] * 4 + ['per_fov'] * 2

    # the intensity column carries the FOV effect of library size
    dapi = summary.loc['intensity_mean_dapi']
    assert dapi['lrt_pvalue'] < 1e-6
    assert dapi['cross_signal_r'] > 0.8
    assert dapi['cross_signal_n_fov'] == obs['fov'].nunique()
    u = series[series['signal'] == 'intensity_mean_dapi'].set_index('fov')['value']
    ls = library[library['layer'] == 'none'].set_index('fov')['random_intercept']
    assert dapi['cross_signal_r'] == pytest.approx(np.corrcoef(u, ls.reindex(u.index))[0, 1])
    # the negative probes carry no FOV effect
    assert summary.loc['negative', 'lrt_pvalue'] > 0.01

    # Benjamini-Hochberg across the signals of the run
    fitted = summary['drift_pearson_p'].notna()
    assert np.allclose(summary.loc[fitted, 'drift_p_adjusted'],
                       false_discovery_control(summary.loc[fitted, 'drift_pearson_p']))
    assert np.isnan(summary.loc['system', 'drift_p_adjusted'])

    assert list(table.columns[:3]) == ['fov', 'fov_rank', 'n_cells']
    assert table['mean_system'].isna().all()
    assert np.allclose(table['mean_area'],
                       obs.groupby('fov')['area_um2'].mean().to_numpy())
    assert np.allclose(table['assigned_fraction'],
                       1.0 - obs.groupby('fov')['unassigned_fraction'].mean().to_numpy())
    assert set(series['value_kind']) == {'reml_random_intercept', 'residual_given_composition'}
    assert set(series['signal']) == set(summary.index) - {'system'}
