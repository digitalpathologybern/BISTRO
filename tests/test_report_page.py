"""
Tests of the HTML report page: the size of the field-of-view (FOV) tiles, the
readers of the cell-type and niche labels, the spatial coherence and marker
AUROC computed without the HVG benchmark, and the assembled page.

Everything runs in process on small synthetic folders, without network access:

    python -m pytest tests/test_report_page.py
"""
import re

import numpy as np
import pandas as pd
import pytest

import generate_report as gr

LAYERS = ['none', 'cpm', 'spanorm-logpac']
CANONICAL = {gr.canonical_layer(layer) for layer in LAYERS}


def _grid(nx, ny, step_x, step_y, jitter=0.0, seed=0):
    rng = np.random.default_rng(seed)
    xs, ys = np.meshgrid(np.arange(nx) * step_x, np.arange(ny) * step_y)
    x = xs.ravel() + rng.normal(0, jitter, xs.size)
    y = ys.ravel() + rng.normal(0, jitter, ys.size)
    return x, y


# ---- FOV tiles ------------------------------------------------------------

def test_tile_size_on_a_regular_grid_is_the_grid_step():
    x, y = _grid(6, 4, 500.0, 400.0)
    dx, dy = gr.fov_tile_size(x, y)
    assert dx == pytest.approx(500.0)
    assert dy == pytest.approx(400.0)


def test_tile_size_off_a_grid_is_smaller_than_the_spacing():
    x, y = _grid(8, 8, 300.0, 300.0, jitter=25.0)
    dx, dy = gr.fov_tile_size(x, y)
    assert 0.7 * 300 < dx < 300 and 0.7 * 300 < dy < 300


def test_tile_size_ignores_missing_and_repeated_centres():
    x, y = _grid(5, 5, 200.0, 200.0)
    x = np.concatenate([x, [np.nan, x[0]]])
    y = np.concatenate([y, [10.0, y[0]]])
    dx, dy = gr.fov_tile_size(x, y)
    assert dx == pytest.approx(200.0) and dy == pytest.approx(200.0)


def test_tile_size_of_identical_centres_is_finite():
    dx, dy = gr.fov_tile_size([5.0, 5.0, 5.0], [1.0, 1.0, 1.0])
    assert np.isfinite(dx) and np.isfinite(dy) and dx > 0 and dy > 0


def test_fov_map_is_drawn_with_missing_centres():
    x, y = _grid(4, 3, 500.0, 500.0)
    fov = pd.DataFrame({'fov': np.arange(len(x)), 'fov_center_x_um': x,
                        'fov_center_y_um': y, 'mean_ls': np.linspace(100, 200, len(x))})
    fov.loc[0, 'fov_center_x_um'] = np.nan
    fig = gr.plot_fov_heatmap(fov)
    assert fig is not None
    gr.plt.close(fig)


# ---- a synthetic run folder ---------------------------------------------

N_CELLS = 120


def _cells():
    rng = np.random.default_rng(3)
    ids = [f'c{i}' for i in range(N_CELLS)]
    return pd.DataFrame({'cell_ID': ids, 'x': rng.uniform(0, 1000, N_CELLS),
                         'y': rng.uniform(0, 800, N_CELLS),
                         'fov': rng.integers(1, 7, N_CELLS),
                         'tissue': rng.choice(['tumour', 'stroma'], N_CELLS)})


def _run_folder(root, goal_metrics=False):
    results = root / 'evaluation'
    batch = results / 'batch_effect'
    batch.mkdir(parents=True)
    cells = _cells()
    cells.to_csv(batch / 'synthetic_cell_overview.csv', index=False)
    rows = []
    for layer, response in (('none', 'library_size'), ('cpm', 'constant_sum'),
                            ('spanorm-logpac', 'pearson_residual')):
        rows.append({'layer': layer, 'dataset': 'synthetic', 'technology': 'CosMx',
                     'response_class': response,
                     'fit_status': 'not_fitted' if response == 'constant_sum' else 'fitted',
                     'model_structure': 'fov', 'fixed_effect_column': 'tissue_annotations',
                     'vc_column': '', 'n_cells': N_CELLS, 'n_fov': 6,
                     'var_random_intercept_reml': 0.04, 'var_ci_lower': 0.02,
                     'var_ci_upper': 0.07, 'drift_pearson_r': -0.6,
                     'drift_pearson_p': 0.01, 'drift_slope': -0.02,
                     'bias_shift_pct': 35.0, 'delta_bic': 120.0, 'lrt_pvalue': 1e-9,
                     'icc_reml': 0.2, 'icc_ci_lower': 0.1, 'icc_ci_upper': 0.3,
                     'shrinkage_factor': 0.97})
    pd.DataFrame(rows).to_csv(batch / 'synthetic_batch_effect_summary.csv', index=False)

    annotation = root / 'annotation'
    annotation.mkdir()
    rng = np.random.default_rng(5)
    for layer in LAYERS:
        pd.DataFrame({'sup.clust': rng.choice(['T cell', 'B cell', 'Epithelial'], N_CELLS)},
                     index=cells['cell_ID']).to_csv(
                         annotation / f'0.75_HVG_{layer}_annotation.csv')
    pd.DataFrame([{'layer': layer, 'reference': 'Synthetic_Atlas.csv',
                   'reference_types': 3} for layer in LAYERS]).to_csv(
                       annotation / 'synthetic_insitutype_inputs.tsv', sep='\t', index=False)

    niche = results / 'niche'
    niche.mkdir()
    for k, layer in enumerate(LAYERS):
        pd.DataFrame([{'dataset': 'synthetic', 'layer': layer, 'lambda': 0.8,
                       'resolution': 0.8, 'n_niches': 3, 'chaos': 0.05 + 0.01 * k,
                       'nmi_region': np.nan, 'max_enrichment': np.nan,
                       'nmi_fov_region': np.nan,
                       'regions_note': 'region labels are computational'}]).to_csv(
                           niche / f'synthetic_niche_summary_{layer}.csv', index=False)
        pd.DataFrame({'cell_ID': cells['cell_ID'],
                      'niche': rng.integers(0, 3, N_CELLS)}).to_csv(
                          niche / f'synthetic_niche_labels_{layer}_lambda0.8_res0.8.csv',
                          index=False)

    if goal_metrics:
        checkpoints = results / 'goal_metrics' / 'checkpoints'
        checkpoints.mkdir(parents=True)
        for k, layer in enumerate(LAYERS):
            pd.DataFrame([{'dataset': 'synthetic', 'layer': layer, 'hvg_fraction': 0.75,
                           'spatial_coherence': 0.40 + 0.05 * k,
                           'marker_auroc_mean': 0.80 + 0.02 * k}]).to_csv(
                               checkpoints / f'synthetic_{layer}.csv', index=False)
    return results


# ---- label readers --------------------------------------------------------

def test_annotation_labels_and_reference_are_read(tmp_path):
    _run_folder(tmp_path)
    frac, labels = gr.read_annotations(str(tmp_path / 'annotation'), 0.75)
    assert frac == 0.75 and set(labels) == CANONICAL
    assert len(labels['none']) == N_CELLS
    ref = gr.read_annotation_reference(str(tmp_path / 'annotation'))
    assert ref == {'names': ['Synthetic_Atlas.csv'], 'types': [3]}


def test_niche_labels_are_read_at_the_requested_setting_only(tmp_path):
    results = _run_folder(tmp_path)
    labels = gr.read_niche_labels(str(results / 'niche'), (0.8, 0.8))
    assert set(labels) == CANONICAL
    assert gr.read_niche_labels(str(results / 'niche'), (0.0, 0.8)) == {}


def test_label_maps_use_the_cell_overview_positions(tmp_path):
    results = _run_folder(tmp_path)
    positions = gr.load_cell_positions(str(results), _cells())
    assert len(positions) == N_CELLS
    _, labels = gr.read_annotations(str(tmp_path / 'annotation'), 0.75)
    fig = gr.plot_label_maps(positions, labels, 'cell types')
    assert fig is not None and len([a for a in fig.axes if a.has_data()]) == len(LAYERS)
    gr.plt.close(fig)


# ---- spatial coherence and marker AUROC without the benchmark ------------

def test_goal_metrics_are_read_when_the_benchmark_was_skipped(tmp_path):
    results = _run_folder(tmp_path, goal_metrics=True)
    stages = gr.resolve_stages(str(results), {'skip_hvg_bench': True,
                                              'skip_goal_metrics': False})
    assert stages['hvg_benchmark']['skipped']
    assert stages['goal_metrics']['computed']
    metrics, inputs = gr.collect_run_metrics(
        str(results), dataset_name='synthetic',
        skipped={'hvg_benchmark': 'switched off'})
    assert inputs['goal_metrics']['found']
    assert inputs['goal_metrics']['source'] == 'goal_metrics'
    coherence = metrics[metrics['metric'] == 'spatial_coherence']
    assert len(coherence) == len(LAYERS)
    assert len(metrics[metrics['metric'] == 'marker_auroc']) == len(LAYERS)


def test_goal_metrics_switched_off_are_not_read(tmp_path):
    results = _run_folder(tmp_path, goal_metrics=True)
    metrics, inputs = gr.collect_run_metrics(
        str(results), dataset_name='synthetic',
        skipped={'hvg_benchmark': 'switched off', 'goal_metrics': 'switched off'})
    assert not inputs['goal_metrics']['found']
    assert not (metrics['metric'] == 'spatial_coherence').any()


# ---- the page -------------------------------------------------------------

CONFIG = {'skip_hvg_bench': True, 'skip_annotation': False, 'skip_pathway': True,
          'skip_batch_effect': False, 'skip_niche': False, 'skip_goal_metrics': False,
          'hvg_threshold': 0.75, 'normalizations': LAYERS}


@pytest.fixture
def page(tmp_path):
    results = _run_folder(tmp_path, goal_metrics=True)
    out = tmp_path / 'report.html'
    gr.generate_html_report(str(results), 'synthetic', str(out),
                            reference_path=str(tmp_path / 'missing.csv'),
                            config=CONFIG)
    return out.read_text()


def test_page_has_an_index_with_a_target_for_every_link(page):
    toc = re.search(r'<nav class="toc">(.*?)</nav>', page, re.S)
    assert toc is not None
    targets = re.findall(r'href="#([^"]+)"', page)
    ids = set(re.findall(r'id="([^"]+)"', page))
    assert targets and set(targets) <= ids


def test_page_orders_the_overview_before_the_fov_section(page):
    order = [page.index(f'id="{anchor}"') for anchor in
             ('summary', 'overview', 'fov', 'celltypes', 'niches')]
    assert order == sorted(order)


def test_page_shows_the_stage_table_model_and_annotation_reference(page):
    assert 'Stages of this run' not in page
    assert 'class="plain' in page
    assert '(1 | FOV)' in page
    assert 'Synthetic_Atlas.csv' in page


def test_page_draws_cell_type_and_niche_maps(page):
    assert '<h3>Cell-type maps</h3>' in page
    assert '<h3>Niche maps</h3>' in page


def test_page_puts_cautions_in_warning_boxes(page):
    assert 'Caution:' in page
    for caution in re.finditer(r'<b>Caution:</b>', page):
        start = page.rfind('<div', 0, caution.start())
        assert 'box warn' in page[start:caution.start()]


def test_page_without_cell_typing_says_so(tmp_path):
    results = _run_folder(tmp_path)
    out = tmp_path / 'report.html'
    gr.generate_html_report(str(results), 'synthetic', str(out),
                            reference_path=str(tmp_path / 'missing.csv'),
                            config=dict(CONFIG, skip_annotation=True,
                                        skip_goal_metrics=True))
    text = out.read_text()
    assert '<h3>Cell-type maps</h3>' not in text
    assert 'Not computed' in text
