"""
Tests of the decision summary for the spatial niche block (block 7) and for
the signal table per field of view (FOV) of block 1.

Everything runs in process on small synthetic tables, without network access:

    python -m pytest tests/test_report_blocks.py
"""
import numpy as np
import pandas as pd
import pytest

import generate_report as gr

LAYERS = ['none', 'cpm', 'spanorm-logpac']
SETTINGS = [(0.0, 0.8), (0.8, 0.5), (0.8, 0.8)]


def _niche_folder(root, with_regions=True):
    folder = root / 'niche'
    folder.mkdir(parents=True)
    rng = np.random.default_rng(7)
    ari_rows = []
    for k, layer in enumerate(LAYERS):
        rows = []
        for lam, res in SETTINGS:
            row = {'dataset': 'synthetic', 'layer': layer, 'lambda': lam,
                   'resolution': res, 'n_niches': 4 + k,
                   'chaos': 0.05 + 0.01 * k + 0.001 * lam,
                   'nmi_region': 0.5 - 0.1 * k if with_regions else np.nan,
                   'max_enrichment': 1.0 + 0.2 * k if with_regions else np.nan,
                   'nmi_fov_region': 0.1 + 0.05 * k if with_regions else np.nan,
                   'regions_note': '' if with_regions else
                   'region labels are computational: diagnostics (i) and (iv) not computed'}
            rows.append(row)
            ari_rows.append({'dataset': 'synthetic', 'layer': layer, 'lambda': lam,
                             'resolution': res,
                             'mean_ari_vs_others': float(rng.uniform(0.3, 0.9)),
                             'n_other_layers': len(LAYERS) - 1})
        pd.DataFrame(rows).to_csv(folder / f'synthetic_niche_summary_{layer}.csv',
                                  index=False)
    pd.DataFrame(ari_rows).to_csv(folder / 'synthetic_niche_mean_ari.csv', index=False)
    matrix = pd.DataFrame(np.eye(len(LAYERS)), index=LAYERS, columns=LAYERS)
    matrix.to_csv(folder / 'synthetic_niche_pairwise_ari_lambda0.8_res0.8.csv')
    return folder


def _block7(root, **kwargs):
    summary = gr.build_decision_summary(str(root), reference_path='missing.csv',
                                        dataset_name='synthetic', **kwargs)
    block = summary['blocks'][6]
    table = summary['table']
    return summary, block, table[table['block'] == gr.BLOCK_NAMES[6]]


def test_block7_rows_carry_their_class_per_row(tmp_path):
    _niche_folder(tmp_path)
    summary, block, rows = _block7(tmp_path, hvg_threshold=0.75)
    assert block['name'] == '7 Spatial niches' and block['status'] == 'computed'
    assert block['figure'] is not None
    assert len(rows) == 6 * len(LAYERS)
    external = rows[rows['evidence_class'] == 'external']['quantity']
    assert set(q.split('[')[0] for q in external) == {'niche_nmi_region',
                                                      'niche_max_enrichment'}
    assert set(rows['evidence_class']) == {'internal', 'external'}
    # the layers are written in the dotted form and ranked by each diagnostic
    chaos = rows[rows['quantity'].str.startswith('niche_chaos[')]
    assert list(chaos['quantity']) == ['niche_chaos[none]', 'niche_chaos[cpm]',
                                       'niche_chaos[spanorm.logpac]']
    assert list(chaos['band']) == ['rank 1 of 3', 'rank 2 of 3', 'rank 3 of 3']
    nmi = rows[rows['quantity'].str.startswith('niche_nmi_region[')]
    assert nmi.iloc[0]['quantity'] == 'niche_nmi_region[none]'
    assert set(rows[rows['quantity'].str.startswith('n_niches[')]['band']) == {'no band'}
    # the metrics carry the setting in their name and the
    # HVG (highly variable gene) threshold
    metrics = summary['metrics']
    sel = metrics[metrics['metric'] == 'niche_chaos[l0.8,r0.8]']
    assert len(sel) == len(LAYERS) and set(sel['hvg_fraction']) == {0.75}
    assert 'niche_mean_ari_vs_others[l0.0,r0.8]' in set(metrics['metric'])


def test_block7_without_region_diagnostics_has_internal_rows_only(tmp_path):
    _niche_folder(tmp_path, with_regions=False)
    summary, block, rows = _block7(tmp_path)
    assert block['status'] == 'computed'
    assert set(rows['evidence_class']) == {'internal'}
    assert set(q.split('[')[0] for q in rows['quantity']) == {
        'niche_chaos', 'niche_mean_ari_vs_others', 'n_niches'}
    assert 'region labels are computational' in block['html']


def test_block7_is_positioned_against_reference_rows_of_either_layer_form(tmp_path):
    _niche_folder(tmp_path)
    ref = pd.DataFrame([
        {'dataset': f'slide{i}', 'platform': 'Xenium', 'layer': 'spanorm-logpac',
         'transformation': None, 'hvg_fraction': 0.75,
         'metric': 'niche_chaos[l0.8,r0.8]', 'value': 0.01 * (i + 1),
         'ci_lower': None, 'ci_upper': None, 'bistro_commit': 'x',
         'cohort_date': '2026-01-01'} for i in range(4)])
    path = tmp_path / 'benchmark_reference_test.csv'
    ref.to_csv(path, index=False)
    summary = gr.build_decision_summary(str(tmp_path), reference_path=str(path),
                                        dataset_name='synthetic')
    rows = summary['table']
    row = rows[rows['quantity'] == 'niche_chaos[spanorm.logpac]'].iloc[0]
    assert row['benchmark_min'] == pytest.approx(0.01)
    assert row['benchmark_max'] == pytest.approx(0.04)
    assert row['percentile_rank'] == pytest.approx(100.0)


def test_skipped_niche_step_is_reported_and_its_files_are_not_read(tmp_path):
    _niche_folder(tmp_path)
    stages = gr.resolve_stages(str(tmp_path), {'skip_niche': True})
    assert stages['niche']['skipped'] and not stages['niche']['computed']
    assert stages['niche']['reason'] == 'skipped by configuration (skip_niche = true)'
    summary, block, rows = _block7(tmp_path, skipped={'niche': stages['niche']['reason']})
    assert block['status'] == 'not computed: skipped by configuration (skip_niche = true)'
    assert len(rows) == 1 and rows.iloc[0]['band'] == 'not computed'
    assert rows.iloc[0]['evidence_class'] == 'internal'
    assert 'would be external' in rows.iloc[0]['recommendation']
    stages = gr.resolve_stages(str(tmp_path / 'niche'), {})
    assert not stages['niche']['computed']
    assert stages['niche']['reason'].startswith(gr.MISSING_INPUT['niche'])


def test_niche_ari_matrices_are_not_taken_for_the_annotation_agreement(tmp_path):
    _niche_folder(tmp_path)
    stages = gr.resolve_stages(str(tmp_path), {})
    assert stages['niche']['computed']
    assert not stages['annotation_agreement']['computed']
    _, inputs = gr.collect_run_metrics(str(tmp_path))
    assert not inputs['annotation_agreement']['found']


def _batch_folder(root):
    folder = root / 'batch_effect'
    folder.mkdir(parents=True)
    pd.DataFrame([{
        'layer': 'none', 'dataset': 'synthetic', 'technology': 'CosMx',
        'response_class': 'library_size', 'fit_status': 'fitted',
        'var_random_intercept_reml': 0.04, 'var_ci_lower': 0.02, 'var_ci_upper': 0.07,
        'drift_pearson_r': -0.6, 'drift_pearson_p': 0.01, 'drift_slope': -0.02,
        'n_fov': 16, 'bias_shift_pct': 35.0, 'delta_bic': 120.0, 'lrt_pvalue': 1e-9,
        'icc_reml': 0.2, 'icc_ci_lower': 0.1, 'icc_ci_upper': 0.3,
        'shrinkage_factor': 0.95}]).to_csv(
            folder / 'synthetic_batch_effect_summary.csv', index=False)
    pd.DataFrame([
        {'signal': 'negative', 'column': 'total_counts_Negative',
         'response_transform': 'log1p', 'status': 'fitted', 'drift_pearson_r': 0.1,
         'drift_p_adjusted': 0.8, 'drift_slope': 0.001, 'cross_signal_r': 0.05},
        {'signal': 'intensity_Mean.DAPI', 'column': 'Mean.DAPI',
         'response_transform': 'log1p', 'status': 'fitted', 'drift_pearson_r': -0.7,
         'drift_p_adjusted': 0.004, 'drift_slope': -0.01, 'cross_signal_r': 0.9},
        {'signal': 'density', 'column': 'fov', 'response_transform': 'log',
         'status': 'not_estimable', 'drift_pearson_r': np.nan,
         'drift_p_adjusted': np.nan, 'drift_slope': np.nan, 'cross_signal_r': np.nan},
    ]).to_csv(folder / 'synthetic_signal_drift_summary.csv', index=False)


def test_block1_lists_the_signals_under_its_band_without_a_band(tmp_path):
    _batch_folder(tmp_path)
    summary = gr.build_decision_summary(str(tmp_path), reference_path='missing.csv',
                                        dataset_name='synthetic')
    block = summary['blocks'][0]
    rows = summary['table']
    signal_rows = rows[rows['quantity'].str.startswith('signal_drift_r[')]
    assert block['status'] == 'computed'
    assert list(signal_rows['quantity']) == [
        'signal_drift_r[negative]', 'signal_drift_r[intensity_Mean.DAPI]',
        'signal_drift_r[density]']
    assert set(signal_rows['band']) == {'no band'}
    assert set(signal_rows['evidence_class']) == {'statistical'}
    assert set(signal_rows['recommendation']) == {'see block 1'}
    assert signal_rows.iloc[1]['dataset_value'] == pytest.approx(-0.7)
    assert 'Descriptive: no benchmark band for these signals.' in block['html']
    assert 'cell density' in block['html'] and 'intensity (Mean.DAPI)' in block['html']
    band_rows = rows[(rows['block'] == gr.BLOCK_NAMES[0])
                     & ~rows['quantity'].str.startswith('signal_drift_r[')]
    assert set(band_rows['band']) == {'moderate'}


def test_block1_shows_no_signal_table_when_the_run_did_not_compute_it(tmp_path):
    _batch_folder(tmp_path)
    summary = gr.build_decision_summary(str(tmp_path), reference_path='missing.csv',
                                        dataset_name='synthetic', fov_signals=False)
    rows = summary['table']
    assert not rows['quantity'].str.startswith('signal_drift_r[').any()
    assert 'Descriptive' not in summary['blocks'][0]['html']


def test_pathway_neutrality_leaves_out_gene_sets_retained_equally_by_every_method(tmp_path):
    # six methods: one gene set separates the last method (|z| = 2.04), one is
    # retained in the same share by all six (no z-score), one is graded
    methods = [f'm{i}' for i in range(1, 7)]
    shares = {'SET_A': [10, 10, 10, 10, 10, 40],
              'SET_B': [2.7777777777777777] * 6,
              'SET_C': [1, 2, 3, 4, 5, 6]}
    assert pd.Series(shares['SET_B']).std() != 0
    rows = [{'gs_name': gs, 'total_n_genes': 36, 'total_genes_overlap': 1,
             'percentage_overlap': v, 'method': m}
            for gs, values in shares.items() for m, v in zip(methods, values)]
    pathway = tmp_path / 'pathway'
    pathway.mkdir()
    pd.DataFrame(rows).to_csv(pathway / 'pathway_analysis_top_0.5_HVG_Hallmarks.csv',
                              index=False)
    (tmp_path / 'evaluation').mkdir()
    metrics, inputs = gr.collect_run_metrics(str(tmp_path / 'evaluation'),
                                             pathway_dir=str(pathway),
                                             dataset_name='synthetic')
    assert inputs['pathway']['found']
    share = metrics[metrics['metric'] == 'pathway_neutrality'].set_index('layer')['value']
    assert share['m6'] == pytest.approx(0.5)
    assert (share.drop('m6') == 0).all()
