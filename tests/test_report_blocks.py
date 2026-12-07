"""
Tests of the decision summary: the spatial niche block (block 7), block 1 with
its signal table per field of view (FOV), the wording of blocks 3, 4 and 5,
and the texts that say why a stage or block was not computed.

Everything runs in process on small synthetic tables, without network access:

    python -m pytest tests/test_report_blocks.py
"""
import json
import re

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


def test_block1_gives_the_direction_of_the_change_along_the_fov_order(tmp_path):
    _batch_folder(tmp_path)
    summary = gr.build_decision_summary(str(tmp_path), reference_path='missing.csv',
                                        dataset_name='synthetic')
    finding = summary['blocks'][0]['finding']
    # slope -0.02 and bias shift 35%: a fall of 100 x 35 / 135 = 26%
    assert 'lowers library size by <b>26%</b>' in finding
    assert 'bias shift 35%' in finding
    assert gr._signed_shift_pct(35.0, 0.02) == pytest.approx(35.0)
    assert gr._signed_shift_pct(35.0, -0.02) == pytest.approx(-100 * 35 / 135)
    assert np.isnan(gr._signed_shift_pct(np.nan, -0.02))


def _benchmark_folder(root, above=True, auroc=True):
    """HVG benchmark checkpoints at the fractions 0.5 and 1.0, three random
    gene sets per layer; with above=False only the first layer beats them."""
    folder = root / 'hvg_benchmark' / 'checkpoints'
    folder.mkdir(parents=True)
    for k, layer in enumerate(LAYERS):
        rows = []
        for frac in (0.5, 1.0):
            row = {'dataset': 'synthetic', 'technology': 'CosMx', 'layer': layer,
                   'normalization': layer, 'transformation': 'log',
                   'hvg_fraction': frac, 'n_clusters': 5,
                   'clustering_stability_median_ari': 0.8,
                   'spatial_coherence': 0.40 + 0.05 * k + 0.01 * frac}
            if auroc:
                row['marker_auroc_mean'] = 0.80 + 0.02 * k
            if frac < 1.0:
                rand = [0.50, 0.55, 0.60]
                row.update(hvg_stability=0.9 if above or k == 0 else 0.52,
                           random_stability_mean=float(np.mean(rand)),
                           random_stability_values=json.dumps(rand))
            rows.append(row)
        pd.DataFrame(rows).to_csv(folder / f'{layer}_checkpoint.csv', index=False)


def _summary(root, **kwargs):
    return gr.build_decision_summary(str(root), reference_path='missing.csv',
                                     dataset_name='synthetic', **kwargs)


def test_block5_compares_the_hvg_set_with_every_random_draw(tmp_path):
    _benchmark_folder(tmp_path)
    block = _summary(tmp_path)['blocks'][4]
    assert block['finding'].startswith(
        'HVG sets give more stable clusters than all 3 random gene sets of the same '
        'size in most layers at the only fraction tested, 50% (layers more stable '
        'than all 3 random gene sets: 50%: 3 of 3).')
    assert ('Gain in cluster stability (ARI) over the mean of the random sets: '
            '50%: median gain 0.35.') in block['finding']


def test_block5_says_when_most_layers_do_not_beat_the_random_sets(tmp_path):
    _benchmark_folder(tmp_path, above=False)
    block = _summary(tmp_path)['blocks'][4]
    assert block['finding'].startswith(
        'In most layers, the HVG set does not give more stable clusters than all 3 '
        'random gene sets of the same size at any fraction tested')
    assert 'Layers more stable than the mean of the random sets: 50%: 1 of 3.' in block['details']


def test_block4_names_the_fractions_and_the_source_of_its_values(tmp_path):
    _benchmark_folder(tmp_path)
    block = _summary(tmp_path)['blocks'][3]
    assert ('spatial coherence and marker AUROC the median over the HVG fractions '
            '50% and 100%, from the HVG benchmark') in block['details']
    # no pathway tables: the third goal is listed as not computed
    assert [m[0] for m in block['missing']] == ['Exploratory baseline']
    assert block['status'].startswith('computed in part: Exploratory baseline not computed')


def test_block4_lists_each_goal_without_values_with_its_reason(tmp_path):
    _benchmark_folder(tmp_path, auroc=False)
    block = _summary(tmp_path)['blocks'][3]
    missing = {label: reason for label, _, reason in block['missing']}
    assert missing['Cell typing and marker discovery'] == gr.GOAL_METRIC_MISSING['marker_auroc']
    html = gr._missing_goals_html(block['missing'])
    assert html.count('<b>Not computed:</b>') == 2
    assert ('Cell typing and marker discovery (marker AUROC): no marker AUROC in the '
            'checkpoints (it needs reference cell-type labels on at least 50 cells') in html


def test_block3_ranks_the_transformations_on_the_comparable_combinations(tmp_path):
    folder = tmp_path / 'transformation'
    folder.mkdir()
    cv = {'none': {'log(x+1)': 0.30, 'log(x+0.1)': 0.05, 'sqrt': 0.40, 'raw': 0.90,
                   'pearson_residuals': 0.20},
          'cpm': {'log(x+1)': 0.32, 'log(x+0.1)': 0.06, 'sqrt': 0.42, 'raw': 0.94},
          'spanorm-pearson': {'log(x+1)': 0.01, 'sqrt': 0.01, 'raw': 0.01}}
    pd.DataFrame([{'normalization': n, 'transformation': t, 'binned_cv': v}
                  for n, values in cv.items() for t, v in values.items()]).to_csv(
                      folder / 'synthetic_transformation_summary.csv', index=False)
    block = _summary(tmp_path)['blocks'][2]
    assert block['finding'] == (
        'Binned CV of each transformation over the combinations whose CV uses most of '
        'the genes (lower: the variance depends less on the mean): Pearson residuals '
        '0.20 (on raw counts only); log family 0.31 (median over 2 normalizations); '
        'square root 0.41 (median over 2 normalizations); no transformation 0.92 '
        '(median over 2 normalizations).')


def test_niche_caution_names_a_layer_only_when_it_is_above_every_other_layer():
    nmi = pd.Series({'none': 0.1, 'cpm': 0.2, 'spanorm.pearson': 0.3})
    out = gr._niche_fov_caution(nmi, (0.8, 0.8), ['spanorm.pearson', 'cpm'], 'ranks first')
    assert len(out) == 1 and out[0].startswith('spanorm.pearson ranks first')
    assert gr._niche_fov_caution(nmi, (0.8, 0.8), ['cpm'], 'ranks first') == []
    tied = pd.Series({'none': 0.3, 'cpm': 0.3})
    assert gr._niche_fov_caution(tied, (0.8, 0.8), ['cpm'], 'ranks first') == []
    assert 'rank 3 of 3 from the lowest' in gr._niche_fov_check(nmi, 'spanorm.pearson')


def test_reasons_are_written_for_the_reader():
    assert gr._reason_text('skipped by configuration (skip_niche = true)') == \
        'switched off in the configuration (<code>skip_niche = true</code>)'
    assert gr._reason_text(gr.MISSING_INPUT['niche']).startswith(
        'no output of this stage was found; <span class="detail">no niche/')
    assert gr._reason_text('failed: ValueError: x < 0').startswith(
        'the report could not compute it <span class="detail">ValueError: x &lt; 0')
    caveat = 'skipped by configuration (skip_annotation = true)' + gr.CAVEAT_HOLDS
    assert gr._reason_text(caveat) == \
        'switched off in the configuration (<code>skip_annotation = true</code>)'
    both = ('Spatial domains and neighborhoods: no spatial coherence; '
            'Exploratory baseline: skipped by configuration (skip_pathway = true)')
    assert gr._reason_text(both) == (
        'Spatial domains and neighborhoods: no spatial coherence; Exploratory '
        'baseline: switched off in the configuration (<code>skip_pathway = true</code>)')


def test_model_table_lists_the_layers_in_the_normalization_order():
    summary = pd.DataFrame([
        {'layer': layer, 'response_class': 'library_size', 'response': 'log1p_rowsum',
         'model_structure': 'fov', 'fixed_effect_column': 'tissue_annotations',
         'vc_column': ''}
        for layer in ['spanorm-logpac', 'cpm', 'none']])
    html = gr.model_table_html(summary)
    assert re.findall(r'<tr><td>([^<]*)</td>', html) == ['none, cpm, spanorm.logpac']
