#!/usr/bin/env python
"""
BISTRO Report Generator
========================

Collects all evaluation outputs and produces a self-contained HTML report
that opens with the decision summary (the output of the decision layer),
also written to decision_summary.csv beside the report.

Usage
-----
    python generate_report.py \\
        --results_dir /path/to/evaluation_output/ \\
        --dataset_name MyDataset \\
        --output_html /path/to/BISTRO_report.html \\
        [--pathway_dir /path/to/pathway/] [--reference benchmark_reference.csv] \\
        [--skip_hvg_bench true|false] [--skip_annotation true|false] \\
        [--skip_pathway true|false] [--skip_batch_effect true|false] \\
        [--skip_niche true|false] [--fov_signals true|false] \\
        [--hvg_threshold 0.75] [--normalizations "none cpm ..."] \\
        [--hvg_fractions "0.1 0.25 0.5 0.75 1.0"] [--annotation_fractions "0.75 1.0"]

The skip flags and the lists are what run_BISTRO.nf resolved for the run. From
them the generator writes stages_computed.json beside the report and marks the
sections and the decision blocks of a skipped stage as not computed, instead
of reading files that another configuration may have left in the run folder.
Without them (an offline call on a run folder) the stages are inferred from
the files found, and stages_computed.json says so.
"""

import argparse
import base64
import io
import os
import sys
from glob import glob
from datetime import datetime

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Rectangle

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'utils'))
from helpers import NORM_ORDER, TRANSFORM_ORDER


# ============================================================================
# Utility
# ============================================================================

def fig_to_base64(fig, dpi=150):
    """Convert a matplotlib figure to a base64-encoded PNG string."""
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=dpi, bbox_inches='tight')
    buf.seek(0)
    encoded = base64.b64encode(buf.read()).decode('utf-8')
    plt.close(fig)
    return encoded


def find_file(results_dir, pattern):
    """Find a single file matching a glob pattern (searches subdirs too)."""
    matches = glob(os.path.join(results_dir, pattern))
    if matches:
        return matches[0]
    matches = glob(os.path.join(results_dir, '**', pattern), recursive=True)
    return matches[0] if matches else None


# ============================================================================
# Section 0: Cell Overview
# ============================================================================

def plot_cell_overview(overview_df):
    """Scatter plot of cells colored by tissue annotation."""
    if overview_df is None or overview_df.empty:
        return None
    if 'x' not in overview_df.columns or 'y' not in overview_df.columns:
        return None
    if 'tissue' not in overview_df.columns:
        return None

    overview_df = overview_df.dropna(subset=['tissue']).copy()
    overview_df['tissue'] = overview_df['tissue'].astype(str)

    # Remove unannotated cells
    overview_df = overview_df[overview_df['tissue'] != 'None']
    if overview_df.empty:
        return None

    tissues = sorted(overview_df['tissue'].unique())
    # tab10 for 10 or fewer categories, tab20 only beyond that. tab20 is built
    # as ten dark/light PAIRS, so using it for a handful of categories hands
    # every second one a washed-out tint; at low alpha those regions render as
    # blank white and the tissue looks absent from the slide.
    if len(tissues) <= 10:
        cmap, n_colors = plt.colormaps['tab10'], 10
    else:
        cmap, n_colors = plt.colormaps['tab20'], 20
    color_map = {t: cmap(i % n_colors) for i, t in enumerate(tissues)}

    fig, ax = plt.subplots(figsize=(8, 7))

    # Markers of size 1.5 at alpha 0.85: smaller and more transparent ones are
    # close to invisible once a slide is subsampled to 50k cells spread over
    # centimetres of tissue, the usual case for a tissue microarray (TMA),
    # where each core holds only a few hundred plotted cells.
    for tissue in tissues:
        sub = overview_df[overview_df['tissue'] == tissue]
        ax.scatter(sub['x'], sub['y'], s=1.5, alpha=0.85, linewidths=0,
                   color=color_map[tissue], label=tissue, rasterized=True)

    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title('Cell Overview (colored by tissue annotation)', fontsize=11)

    # Legend outside plot
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles, labels, loc='center left', bbox_to_anchor=(1.02, 0.5),
              fontsize=7, markerscale=8, frameon=False)

    plt.tight_layout()
    return fig


# ============================================================================
# Section 0b: Pipeline diagnostics
# ----------------------------------------------------------------------------
# Checks of the inputs of a run, each with what it shows:
#
#   * annotation coverage        the share of cells with a tissue label; a
#                                coordinate-space or merge-key mismatch leaves
#                                cells unannotated while the run completes
#   * annotation coherence       whether neighbouring cells share their label;
#                                labels merged onto the wrong cells give full
#                                coverage but scattered labels
#   * polygon overlay            the annotation polygons over the cells;
#                                polygons in other units lie beside them
#   * FOV map                    the FOV (field of view) assignment, native
#                                or rasterized
#   * per-FOV library size       the acquisition drift, in space
# ============================================================================

def _annotation_coherence(df, k=15, max_cells=20000, seed=0):
    """
    Mean fraction of each cell's k nearest spatial neighbours that share its
    tissue label.

    Real tissue regions are contiguous, so correctly merged annotations score
    high (typically > 0.8). Labels attached to the wrong cells look like noise
    and collapse towards the chance level, which is roughly the sum of squared
    category frequencies. This is the only diagnostic here that distinguishes
    "annotated correctly" from "annotated, but with another cell's label".
    """
    try:
        from scipy.spatial import cKDTree
    except Exception:
        return None, None

    sub = df.dropna(subset=['tissue', 'x', 'y'])
    sub = sub[sub['tissue'].astype(str) != 'None']
    if len(sub) < k + 1:
        return None, None
    if len(sub) > max_cells:
        sub = sub.sample(n=max_cells, random_state=seed)

    coords = sub[['x', 'y']].to_numpy()
    labels = sub['tissue'].astype(str).to_numpy()
    tree = cKDTree(coords)
    # k+1 because the first neighbour returned is the cell itself
    _, idx = tree.query(coords, k=min(k + 1, len(sub)))
    if idx.ndim == 1:
        return None, None
    neigh = labels[idx[:, 1:]]
    observed = float((neigh == labels[:, None]).mean())

    freq = pd.Series(labels).value_counts(normalize=True).to_numpy()
    chance = float((freq ** 2).sum())
    return observed, chance


def _diag_flag(ok, warn=False):
    if warn:
        return '<span style="color:#b26a00;font-weight:600">WARN</span>'
    return ('<span style="color:#1a7f37;font-weight:600">PASS</span>' if ok
            else '<span style="color:#b42318;font-weight:600">FAIL</span>')


def build_diagnostics_table(df, polygons=None):
    """HTML table of input-integrity checks with pass/warn/fail flags."""
    rows = []
    n = len(df)

    # ---- coordinates -------------------------------------------------------
    xr = (df['x'].min(), df['x'].max())
    yr = (df['y'].min(), df['y'].max())
    span_x, span_y = xr[1] - xr[0], yr[1] - yr[0]
    rows.append(("Cells plotted", f"{n:,}", _diag_flag(n > 0)))
    rows.append(("Coordinate range (um)",
                 f"x [{xr[0]:,.0f}, {xr[1]:,.0f}], y [{yr[0]:,.0f}, {yr[1]:,.0f}]",
                 _diag_flag(span_x > 0 and span_y > 0)))

    # ---- annotation coverage ----------------------------------------------
    if 'tissue' in df.columns:
        t = df['tissue'].astype(str)
        annotated = int(((~df['tissue'].isna()) & (t != 'None')).sum())
        pct = 100.0 * annotated / max(1, n)
        rows.append(("Cells with a tissue annotation",
                     f"{annotated:,} of {n:,} ({pct:.1f}%)",
                     _diag_flag(pct >= 50, warn=(1 <= pct < 50))))
        ncat = df.loc[(~df['tissue'].isna()) & (t != 'None'), 'tissue'].nunique()
        rows.append(("Distinct tissue categories", f"{ncat}",
                     _diag_flag(ncat > 0)))

        obs, chance = _annotation_coherence(df)
        if obs is not None:
            rows.append((
                "Annotation spatial coherence",
                f"{obs:.3f} (chance {chance:.3f}) over 15 nearest neighbours",
                _diag_flag(obs >= 0.7, warn=(chance + 0.05 < obs < 0.7))))

    # ---- FOVs --------------------------------------------------------------
    if 'fov' in df.columns and df['fov'].notna().any():
        nf = df['fov'].nunique()
        per = df.groupby('fov').size()
        rows.append(("Fields of view", f"{nf:,}", _diag_flag(nf > 0)))
        rows.append(("Cells per FOV (plotted subsample)",
                     f"min {per.min():,}, median {int(per.median()):,}, max {per.max():,}",
                     _diag_flag(per.min() > 0)))

    # ---- polygons ----------------------------------------------------------
    if polygons is not None and len(polygons):
        pb = polygons.total_bounds
        inside = None
        try:
            from shapely.geometry import Point
            from shapely.strtree import STRtree
            geoms = list(polygons.geometry)
            tree = STRtree(geoms)
            samp = df.sample(n=min(5000, len(df)), random_state=0)
            hit = 0
            for x, y in zip(samp['x'], samp['y']):
                p = Point(x, y)
                if any(geoms[i].contains(p) for i in tree.query(p)):
                    hit += 1
            inside = 100.0 * hit / len(samp)
        except Exception:
            pass
        rows.append(("Annotation polygon bounds (um)",
                     f"x [{pb[0]:,.0f}, {pb[2]:,.0f}], y [{pb[1]:,.0f}, {pb[3]:,.0f}]",
                     _diag_flag(True)))
        if inside is not None:
            rows.append(("Sampled cells falling inside a polygon",
                         f"{inside:.1f}%",
                         _diag_flag(inside >= 50, warn=(1 <= inside < 50))))

    body = "\n".join(
        f"<tr><td style='padding:4px 12px'>{k}</td>"
        f"<td style='padding:4px 12px'><code>{v}</code></td>"
        f"<td style='padding:4px 12px'>{f}</td></tr>"
        for k, v, f in rows)
    return (
        "<table style='border-collapse:collapse;font-size:13px;margin:8px 0'>"
        "<tr><th style='text-align:left;padding:4px 12px'>Check</th>"
        "<th style='text-align:left;padding:4px 12px'>Value</th>"
        "<th style='text-align:left;padding:4px 12px'>Status</th></tr>"
        f"{body}</table>")


def plot_diagnostics(df, polygons=None):
    """
    Four-panel diagnostic figure.

    A  cells coloured by tissue with annotation polygon outlines overlaid
    B  zoom on the densest FOV, one marker per cell
    C  cells coloured by FOV identifier
    D  per-FOV mean library size in space
    """
    have_fov = 'fov' in df.columns and df['fov'].notna().any()
    have_ls = 'library_size' in df.columns and df['library_size'].notna().any()

    fig, axes = plt.subplots(2, 2, figsize=(13, 11))
    axA, axB, axC, axD = axes.ravel()

    ann = df.dropna(subset=['tissue']).copy()
    ann['tissue'] = ann['tissue'].astype(str)
    ann = ann[ann['tissue'] != 'None']
    tissues = sorted(ann['tissue'].unique())
    cmap = plt.colormaps['tab10' if len(tissues) <= 10 else 'tab20']
    ncol = 10 if len(tissues) <= 10 else 20
    tcol = {t: cmap(i % ncol) for i, t in enumerate(tissues)}

    # ---- A: annotation with polygon overlay --------------------------------
    axA.scatter(df['x'], df['y'], s=0.8, c='#d9d9d9', linewidths=0,
                label='unannotated', rasterized=True)
    for t in tissues:
        s = ann[ann['tissue'] == t]
        axA.scatter(s['x'], s['y'], s=0.8, color=tcol[t], linewidths=0,
                    label=t, rasterized=True)
    if polygons is not None and len(polygons):
        try:
            polygons.boundary.plot(ax=axA, color='black', linewidth=0.6)
            axA.set_title('A. Tissue annotation with polygon outlines\n'
                          '(outlines must sit on the cells, not beside them)',
                          fontsize=10)
        except Exception:
            axA.set_title('A. Tissue annotation', fontsize=10)
    else:
        axA.set_title('A. Tissue annotation (grey = unannotated)', fontsize=10)
    axA.set_aspect('equal'); axA.axis('off')
    axA.legend(loc='center left', bbox_to_anchor=(1.0, 0.5), fontsize=6,
               markerscale=8, frameon=False)

    # ---- B: zoom on the busiest FOV ----------------------------------------
    if have_fov and len(ann):
        # Prefer the FOV carrying the most distinct labels, since a boundary
        # between regions is where scrambling is most obvious. On a TMA every
        # core holds a single tissue, so fall back to a window spanning several
        # cores rather than showing one uniform patch.
        div = ann.groupby('fov')['tissue'].nunique()
        if div.max() > 1:
            pick = div.idxmax()
            z = ann[ann['fov'] == pick]
            where = f'FOV {pick}, {div.max()} labels'
        else:
            cx, cy = ann['x'].median(), ann['y'].median()
            w = 0.25 * max(ann['x'].max() - ann['x'].min(),
                           ann['y'].max() - ann['y'].min())
            z = ann[(ann['x'].between(cx - w, cx + w))
                    & (ann['y'].between(cy - w, cy + w))]
            where = (f'central {2 * w:,.0f} um window, '
                     f'{z["tissue"].nunique()} labels '
                     f'(every FOV is single-tissue here)')
        for t in sorted(z['tissue'].unique()):
            s = z[z['tissue'] == t]
            axB.scatter(s['x'], s['y'], s=10, color=tcol[t], linewidths=0,
                        alpha=0.9, label=t)
        axB.set_title(f'B. Zoom, {where}\nlabels should form patches; '
                      f'salt-and-pepper means they are on the wrong cells',
                      fontsize=10)
        axB.legend(fontsize=6, frameon=False, markerscale=1.5)
    else:
        axB.text(0.5, 0.5, 'no FOV column available', ha='center',
                 va='center', transform=axB.transAxes, fontsize=9, color='grey')
        axB.set_title('B. Zoom unavailable', fontsize=10)
    axB.set_aspect('equal'); axB.axis('off')

    # ---- C: FOV identity ---------------------------------------------------
    if have_fov:
        codes = pd.Categorical(df['fov']).codes
        axC.scatter(df['x'], df['y'], s=0.8, c=codes, cmap='nipy_spectral',
                    linewidths=0, rasterized=True)
        cen = df.groupby('fov')[['x', 'y']].mean()
        axC.scatter(cen['x'], cen['y'], s=6, c='black', marker='+')
        axC.set_title(f'C. FOV assignment ({df["fov"].nunique()} FOVs, '
                      f'crosses = centres)', fontsize=10)
    else:
        axC.text(0.5, 0.5, 'no FOV column available', ha='center', va='center',
                 transform=axC.transAxes, fontsize=9, color='grey')
        axC.set_title('C. FOV assignment unavailable', fontsize=10)
    axC.set_aspect('equal'); axC.axis('off')

    # ---- D: per-FOV mean library size --------------------------------------
    if have_fov and have_ls:
        g = df.groupby('fov').agg(x=('x', 'mean'), y=('y', 'mean'),
                                  ls=('library_size', 'mean'))
        sc = axD.scatter(g['x'], g['y'], c=g['ls'], s=60, cmap='viridis',
                         edgecolors='none')
        fig.colorbar(sc, ax=axD, fraction=0.046, label='mean library size')
        axD.set_title('D. Mean library size per FOV\n'
                      '(a smooth gradient indicates acquisition drift)',
                      fontsize=10)
    else:
        axD.text(0.5, 0.5, 'library size or FOV unavailable', ha='center',
                 va='center', transform=axD.transAxes, fontsize=9, color='grey')
        axD.set_title('D. Library size map unavailable', fontsize=10)
    axD.set_aspect('equal'); axD.axis('off')

    plt.tight_layout()
    return fig


def load_annotation_polygons(results_dir):
    """Load transformed (micrometre-space) annotation polygons, if written."""
    path = find_file(results_dir, "*tissue_polygons*.geojson")
    if not path:
        return None
    try:
        import geopandas as gpd
        return gpd.read_file(path)
    except Exception:
        return None


# ============================================================================
# Section 1: Batch Effect figures
# ============================================================================

def plot_fov_heatmap(fov_df):
    """Rasterized 2D heatmap of mean library size per FOV."""
    if fov_df is None or fov_df.empty:
        return None
    if 'fov_center_x_um' not in fov_df.columns or 'fov_center_y_um' not in fov_df.columns:
        return None

    fig, ax = plt.subplots(figsize=(7, 6))
    norm = mcolors.Normalize(vmin=fov_df['mean_ls'].min(), vmax=fov_df['mean_ls'].max())
    cmap = plt.cm.plasma

    # Estimate FOV tile size from spacing
    xs = sorted(fov_df['fov_center_x_um'].unique())
    ys = sorted(fov_df['fov_center_y_um'].unique())
    dx = np.median(np.diff(xs)) if len(xs) > 1 else 0.5
    dy = np.median(np.diff(ys)) if len(ys) > 1 else 0.5

    for _, row in fov_df.iterrows():
        x = row['fov_center_x_um'] - dx / 2
        y = row['fov_center_y_um'] - dy / 2
        color = cmap(norm(row['mean_ls']))
        rect = Rectangle((x, y), dx, dy, linewidth=0.3,
                          edgecolor='white', facecolor=color)
        ax.add_patch(rect)

    ax.set_xlim(fov_df['fov_center_x_um'].min() - dx,
                fov_df['fov_center_x_um'].max() + dx)
    ax.set_ylim(fov_df['fov_center_y_um'].min() - dy,
                fov_df['fov_center_y_um'].max() + dy)
    ax.set_aspect('equal')
    ax.axis('off')
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    plt.colorbar(sm, ax=ax, fraction=0.046, pad=0.02, label='Mean Library Size')
    ax.set_title('Mean Library Size per FOV')
    plt.tight_layout()
    return fig


def plot_tissue_barplot(tissue_df):
    """Vertical barplot of mean library size per tissue region."""
    if tissue_df is None or tissue_df.empty:
        return None

    df = tissue_df.sort_values('mean_ls', ascending=False)
    df['tissue_region'] = df['tissue_region'].astype(str)
    fig, ax = plt.subplots(figsize=(max(4, len(df) * 0.8), 5))
    bars = ax.bar(df['tissue_region'], df['mean_ls'],
                  color='#4C72B0', edgecolor='black', linewidth=0.5)

    if 'std_ls' in df.columns:
        ax.errorbar(df['tissue_region'], df['mean_ls'], yerr=df['std_ls'],
                     fmt='none', ecolor='black', capsize=3, linewidth=0.8)

    ax.set_ylabel('Mean Library Size')
    ax.set_title('Mean Library Size per Tissue Region')
    ax.tick_params(axis='x', rotation=45)
    for label in ax.get_xticklabels():
        label.set_ha('right')
    plt.tight_layout()
    return fig


# ----------------------------------------------------------------------------
# Layer classes of the batch-effect summary
# ----------------------------------------------------------------------------
# The batch-effect stage assigns every normalization layer to a response class
# before any fit (response_class) and writes what happened to it (fit_status).
# The report reads both. In the long metrics table they travel as numeric
# codes (metrics 'response_class' and 'fit_status').
RESPONSE_CLASS_CODES = {'library_size': 0, 'pearson_residual': 1,
                        'constant_sum': 2}
FIT_STATUS_CODES = {'fitted': 0, 'fitted_not_converged': 1,
                    'not_applicable_constant_library_size': 2, 'failed': 3}
FITTED_STATUSES = ('fitted', 'fitted_not_converged')
FIT_STATUS_CONSTANT = 'not_applicable_constant_library_size'
RESIDUAL_GROUP_LABEL = 'per-cell mean residual'
# Bars: blue and vermillion of the Okabe-Ito palette (colour-vision safe).
COLOR_POSITIVE = '#0072B2'
COLOR_NEGATIVE = '#D55E00'
COLOR_RESIDUAL = '#CC79A7'
INK = '#222222'
# A layer that gives every cell the same library size is listed in the
# per-layer plots as a grey row across the plot, without a bar.
NO_VARIABILITY_COLOR = '#E3E3E3'
NO_VARIABILITY_LABEL = 'no variability between FOVs'
# The same layers in the band column of the decision summary and in the
# fit_status column of the Summary Table of section 1. The batch-effect
# tables keep the status code FIT_STATUS_CONSTANT.
CONSTANT_LAYER_LABEL = f'{NO_VARIABILITY_LABEL} (constant library size)'
FIT_STATUS_DISPLAY = {FIT_STATUS_CONSTANT: CONSTANT_LAYER_LABEL}


def no_variability_sentence(layers, quantity='delta BIC'):
    """The sentence under a per-layer plot that explains its grey rows."""
    return (f'Grey rows ({", ".join(layers)}): these layers give every cell '
            f'the same total, so no library-size variability is left between '
            f'FOVs and there is no {quantity} to show.')


def _grey_rows(ax, positions):
    """A grey band across the whole width of the axes at each row position.
    The x data limits are kept as they were, so that the bands do not widen
    the x axis."""
    x_interval = ax.dataLim.intervalx.copy()
    for y in positions:
        ax.axhspan(y - 0.4, y + 0.4, color=NO_VARIABILITY_COLOR, linewidth=0,
                   zorder=0)
    ax.dataLim.intervalx = x_interval


def _no_variability_handle():
    from matplotlib.patches import Patch
    return Patch(facecolor=NO_VARIABILITY_COLOR, edgecolor='none',
                 label=NO_VARIABILITY_LABEL)


# Columns of the batch-effect summary shown in section 1 of the report (the
# CSV holds every column).
SUMMARY_TABLE_COLUMNS = [
    'layer', 'response_class', 'fit_status', 'n_cells', 'n_fov',
    'lrt_statistic', 'lrt_pvalue', 'lrt_qvalue', 'delta_bic',
    'var_random_intercept_reml', 'var_ci_lower', 'var_ci_upper',
    'sigma2_reml', 'icc_reml', 'icc_ci_lower', 'icc_ci_upper',
    'shrinkage_factor', 'drift_pearson_r', 'drift_pearson_p', 'drift_slope',
    'drift_slope_se', 'bias_shift_pct', 'model_structure', 'var_vc_reml',
]


def _status_key(fit_status):
    """'failed: <ErrorType>: <message>' reads as 'failed'."""
    s = str(fit_status)
    return 'failed' if s.startswith('failed') else s


def summary_table_for_display(summary_df, columns=SUMMARY_TABLE_COLUMNS):
    """The columns of a batch-effect summary shown in the Summary Table of
    section 1, with each fit_status code in FIT_STATUS_DISPLAY replaced by
    its label. The summary itself is not changed."""
    shown = [c for c in columns if c in summary_df.columns]
    table = summary_df[shown].copy()
    if 'fit_status' in table.columns:
        table['fit_status'] = table['fit_status'].replace(FIT_STATUS_DISPLAY)
    return table


# Class of the Summary Table of section 1 and width of its fit_status column
# when that column shows a label of FIT_STATUS_DISPLAY. The label is about 40
# ch wide at the table font size, so it stays on one line in a table whose
# columns all get their minimum width; a longer status wraps at this width.
SUMMARY_TABLE_CLASS = 'summary-table'
STATUS_LABEL_WIDTH = '42ch'


def summary_table_css(table):
    """The CSS rule that sets the fit_status column of the Summary Table to
    STATUS_LABEL_WIDTH, or '' when the column shows no label of
    FIT_STATUS_DISPLAY. table: the output of summary_table_for_display."""
    if 'fit_status' not in table.columns or \
            not table['fit_status'].isin(list(FIT_STATUS_DISPLAY.values())).any():
        return ''
    k = list(table.columns).index('fit_status') + 1
    return (f'table.{SUMMARY_TABLE_CLASS} th:nth-child({k}), '
            f'table.{SUMMARY_TABLE_CLASS} td:nth-child({k}) '
            f'{{ width: {STATUS_LABEL_WIDTH}; min-width: {STATUS_LABEL_WIDTH}; }}')


def _code_to_name(code, codes):
    for name, c in codes.items():
        if code is not None and np.isfinite(code) and int(round(code)) == c:
            return name
    return None


def layer_classes(summary_df):
    """
    A copy of a batch-effect summary with response_class and fit_status on
    every row and a boolean column 'fitted' (fit_status fitted or
    fitted_not_converged).

    For a summary without these two columns, the classes are derived from
    the flags it carries (response_is_library_size False: pearson_residual;
    response_degenerate True: constant_sum; otherwise library_size) and a row
    counts as fitted when it has a delta BIC.
    """
    df = summary_df.copy()
    if 'response_class' not in df.columns:
        cls = pd.Series('library_size', index=df.index)
        if 'response_degenerate' in df.columns:
            deg = df['response_degenerate'].astype(str).str.lower() == 'true'
            cls[deg] = 'constant_sum'
        if 'response_is_library_size' in df.columns:
            lib = df['response_is_library_size'].astype(str).str.lower() == 'true'
            cls[~lib] = 'pearson_residual'
        df['response_class'] = cls
    if 'fit_status' not in df.columns:
        has = df['delta_bic'].notna() if 'delta_bic' in df.columns else False
        df['fit_status'] = np.where(has, 'fitted', 'failed')
        df.loc[df['response_class'] == 'constant_sum', 'fit_status'] = \
            FIT_STATUS_CONSTANT
    df['response_class'] = df['response_class'].fillna('').astype(str)
    df['fit_status'] = df['fit_status'].fillna('').astype(str)
    df['fitted'] = df['fit_status'].isin(FITTED_STATUSES)
    return df


def _library_size_layers(intercepts_df):
    """Layers of an intercepts table whose response is a library size: from
    its response_class column, or, for a table without that column, the
    layers that carry a relative bias."""
    if 'response_class' in intercepts_df.columns:
        sel = intercepts_df[intercepts_df['response_class'] == 'library_size']
    else:
        sel = intercepts_df[intercepts_df['relative_bias'].notna()]
    sel = sel[sel['random_intercept'].notna()]
    return list(pd.unique(sel['layer']))


def constant_layers(summary_df):
    """Layers of a batch-effect summary that give every cell the same library
    size (response class constant_sum), in the order of NORM_ORDER."""
    if summary_df is None or summary_df.empty:
        return []
    df = layer_classes(summary_df)
    found = list(pd.unique(df.loc[df['response_class'] == 'constant_sum', 'layer']))
    rank = {name: i for i, name in enumerate(NORM_ORDER)}
    return sorted(found, key=lambda l: rank.get(canonical_layer(l), len(rank)))


def plot_delta_bic(summary_df):
    """
    Delta BIC of every layer, in two groups: the layers with a library-size
    response and, apart, the Pearson-residual layers, which are modelled on
    their per-cell mean residual. The layers that give every cell the same
    library size have no fit; they are rows of the library-size group, below
    its bars, filled by a grey band. The markers are the Benjamini-Hochberg
    q-values of the LRT over the fitted layers. A failed layer is named by the
    caller under the plot.
    """
    if summary_df is None or summary_df.empty:
        return None

    constant = constant_layers(summary_df)
    df = layer_classes(summary_df)
    df = df[df['fitted'] & df['delta_bic'].notna()]
    groups = [
        ('Layers with a library-size response',
         df[df['response_class'] == 'library_size'], constant),
        (f'Pearson-residual layers ({RESIDUAL_GROUP_LABEL})',
         df[df['response_class'] == 'pearson_residual'], []),
    ]
    groups = [(t, g.sort_values('delta_bic', ascending=True), grey)
              for t, g, grey in groups if len(g) or grey]
    if not groups:
        return None

    heights = [0.42 * (len(g) + len(grey)) + 0.9 for _, g, grey in groups]
    fig, axes = plt.subplots(len(groups), 1, squeeze=False,
                             figsize=(8, sum(heights) + (1.2 if constant else 0.8)),
                             gridspec_kw={'height_ratios': heights})
    for ax, (title, g, grey) in zip(axes[:, 0], groups):
        # grey rows at the bottom of the group, bars above them (largest on top)
        grey_y = list(range(len(grey)))[::-1]
        bar_y = np.arange(len(grey), len(grey) + len(g))
        values = g['delta_bic'].to_numpy(dtype=float)
        colors = [COLOR_POSITIVE if v > 0 else COLOR_NEGATIVE for v in values]
        ax.barh(bar_y, values, color=colors, edgecolor='black',
                linewidth=0.5, height=0.6, zorder=3)
        _grey_rows(ax, grey_y)
        ax.set_yticks(list(grey_y) + list(bar_y))
        ax.set_yticklabels(list(grey) + list(g['layer']))
        ax.set_ylim(-0.6, len(grey) + len(g) - 0.4)
        ax.axvline(0, color='black', linewidth=0.8)
        nonzero = np.abs(values[values != 0])
        if len(nonzero) and nonzero.max() / max(nonzero.min(), 1.0) > 100:
            ax.set_xscale('symlog', linthresh=10)
        if not len(values):
            ax.set_xlim(0, 1)
            ax.set_xticks([])
        ax.set_title(title, fontsize=10, loc='left')
        ax.margins(x=0.12)
        for k, (_, row) in zip(bar_y, g.iterrows()):
            qval = row.get('lrt_qvalue', row.get('lrt_pvalue', np.nan))
            if not np.isfinite(qval):
                marker = ''
            elif qval < 0.001:
                marker = '***'
            elif qval < 0.01:
                marker = '**'
            elif qval < 0.05:
                marker = '*'
            else:
                marker = 'n.s.'
            v = float(row['delta_bic'])
            ax.annotate(marker, (v, k), xytext=(4 if v >= 0 else -4, 0),
                        textcoords='offset points', va='center',
                        ha='left' if v >= 0 else 'right', fontsize=8,
                        color=INK)
    axes[-1, 0].set_xlabel('Delta BIC (positive = MELM preferred; both criteria '
                           'count the residual variance)')
    fig.suptitle('FOV Batch Effect: Model Comparison (LR vs MELM)', fontsize=11)
    if constant:
        fig.legend(handles=[_no_variability_handle()], loc='lower center',
                   bbox_to_anchor=(0.5, 0.0), frameon=False, fontsize=9)
        plt.tight_layout(rect=(0, 0.06, 1, 1))
    else:
        plt.tight_layout()
    return fig


def _by_fov_index(df):
    """
    The rows of an intercepts table sorted along the FOV index, and that index:
    the column fov_index where the table carries it, else the rank of the FOV
    identifier.
    """
    if 'fov_index' in df.columns and df['fov_index'].notna().all():
        df = df.sort_values('fov_index')
        return df, df['fov_index'].to_numpy(dtype=float)
    df = df.sort_values('fov')
    return df, np.arange(len(df), dtype=float)


def plot_drift_and_sd(intercepts_df, constant=()):
    """
    Side-by-side: (left) the FOV random intercepts u_j of the raw-counts layer
    against the FOV index with the regression of u_j on the index (slope, r,
    p, as the batch-effect summary reports them), the y axis labelled in
    relative bias, 100 (exp(u_j) - 1) percent; (right) SD of the random
    intercepts of the layers with a library-size response, with a grey row for
    each layer named in constant (same library size in every cell).
    """
    if intercepts_df is None or intercepts_df.empty:
        return None

    layers = intercepts_df['layer'].unique()
    target = 'none' if 'none' in layers else layers[0]
    lib_layers = _library_size_layers(intercepts_df)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5),
                                    gridspec_kw={'width_ratios': [2.5, 1]})

    # ---- Left: drift scatter for the target layer ----
    df_target, fov_idx = _by_fov_index(intercepts_df[intercepts_df['layer'] == target])
    u = df_target['random_intercept'].to_numpy(dtype=float)
    ok = np.isfinite(u)

    ax1.scatter(fov_idx[ok], u[ok], s=20, alpha=0.7, color=COLOR_POSITIVE,
                edgecolors='black', linewidth=0.3)

    stats_line = ''
    if ok.sum() > 2 and np.std(u[ok]) > 0:
        from scipy.stats import linregress
        fit = linregress(fov_idx[ok], u[ok])
        ax1.plot(fov_idx[ok], fit.intercept + fit.slope * fov_idx[ok],
                 color=COLOR_NEGATIVE, linewidth=1.5)
        # in the title, so that the numbers never cover a point
        stats_line = (f'\nslope of u_j = {fit.slope:.4g} per FOV, '
                      f'r = {fit.rvalue:.3f}, p = {fit.pvalue:.2e}')

    ax1.axhline(0, color='grey', linestyle='--', linewidth=0.5)
    ax1.set_xlabel('FOV index (rank of the FOV in acquisition order)')
    if target in lib_layers:
        from matplotlib.ticker import FuncFormatter
        ax1.yaxis.set_major_formatter(FuncFormatter(
            lambda val, _pos: f'{100.0 * (np.exp(val) - 1.0):+.0f}%'))
        ax1.set_ylabel('Relative bias, 100 (exp(u_j) - 1) %  (u_j on a linear axis)')
    else:
        ax1.set_ylabel('Random intercept u_j (per-cell mean residual)')
    ax1.set_title(f'FOV Signal Drift (layer: {target}){stats_line}', fontsize=11)

    # ---- Right: SD of the random intercepts, library-size layers only ----
    _draw_sd_barplot(ax2, intercepts_df, 'Random Intercept Variability',
                     highlight=target, constant=constant)

    if len(constant):
        fig.legend(handles=[_no_variability_handle()], loc='lower right',
                   bbox_to_anchor=(1.0, 0.0), frameon=False, fontsize=9)
        plt.tight_layout(rect=(0, 0.06, 1, 1))
    else:
        plt.tight_layout()
    return fig


def _draw_raster_schematic(ax, fov_centers, scan_direction, title):
    """
    Draw a schematic of the FOV grid with arrows showing the rasterization
    direction and FOV numbering order.
    """
    if fov_centers is None or fov_centers.empty:
        ax.text(0.5, 0.5, 'No FOV coordinates', ha='center', va='center',
                transform=ax.transAxes, fontsize=9, color='grey')
        ax.set_title(title)
        return

    centers = fov_centers.sort_values('fov')
    n_fovs = len(centers)

    # Color by FOV index
    norm = mcolors.Normalize(vmin=0, vmax=max(n_fovs - 1, 1))
    cmap = plt.cm.viridis

    # Estimate tile size from spacing
    xs = sorted(centers['fov_center_x_um'].unique())
    ys = sorted(centers['fov_center_y_um'].unique())
    dx = np.median(np.diff(xs)) if len(xs) > 1 else 0.5
    dy = np.median(np.diff(ys)) if len(ys) > 1 else 0.5

    for _, row in centers.iterrows():
        x = row['fov_center_x_um'] - dx / 2
        y = row['fov_center_y_um'] - dy / 2
        color = cmap(norm(row['fov']))
        rect = Rectangle((x, y), dx, dy, linewidth=0.3,
                          edgecolor='white', facecolor=color)
        ax.add_patch(rect)

    # Draw arrows showing scan direction.
    # Prioritize row/column transitions (jumps between rows or columns),
    # which are the most informative for understanding the scan pattern.
    # Always show the first transition and at least one more.
    if n_fovs > 1:
        # Classify each consecutive pair as "inline" or "transition"
        transitions = []  # indices where a row/col jump occurs
        inlines = []      # indices within the same row/col
        for i in range(n_fovs - 1):
            r0 = centers.iloc[i]
            r1 = centers.iloc[i + 1]
            ddx = abs(r1['fov_center_x_um'] - r0['fov_center_x_um'])
            ddy = abs(r1['fov_center_y_um'] - r0['fov_center_y_um'])
            # A transition is when movement occurs in both axes or
            # primarily in the non-scan axis
            if scan_direction == 'row':
                is_transition = ddy > dy * 0.5  # significant Y jump = new row
            else:
                is_transition = ddx > dx * 0.5  # significant X jump = new column
            if is_transition:
                transitions.append(i)
            else:
                inlines.append(i)

        # Always draw the first transition and subsample the rest
        arrows_to_draw = set()
        if transitions:
            arrows_to_draw.add(transitions[0])  # first row/col transition
            if len(transitions) > 1:
                arrows_to_draw.add(transitions[1])  # second transition
            # Add a few more transitions spread across the slide
            step = max(1, len(transitions) // 4)
            for idx in transitions[::step]:
                arrows_to_draw.add(idx)

        # Also draw a few inline arrows to show within-row direction
        inline_step = max(1, len(inlines) // 6)
        for idx in inlines[::inline_step]:
            arrows_to_draw.add(idx)

        for i in sorted(arrows_to_draw):
            r0 = centers.iloc[i]
            r1 = centers.iloc[i + 1]
            ax.annotate('', xy=(r1['fov_center_x_um'], r1['fov_center_y_um']),
                        xytext=(r0['fov_center_x_um'], r0['fov_center_y_um']),
                        arrowprops=dict(arrowstyle='->', color='red',
                                        lw=1.0, alpha=0.7))

    ax.set_xlim(centers['fov_center_x_um'].min() - dx,
                centers['fov_center_x_um'].max() + dx)
    ax.set_ylim(centers['fov_center_y_um'].min() - dy,
                centers['fov_center_y_um'].max() + dy)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title(title, fontsize=10, fontweight='bold')

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    plt.colorbar(sm, ax=ax, fraction=0.046, pad=0.02, label='FOV index')


def _draw_drift_scatter(ax, intercepts_df, drift_r, drift_p, drift_slope, title):
    """Draw a drift scatter plot on the given axes."""
    df, fov_idx = _by_fov_index(intercepts_df)
    bias = df['relative_bias'].values

    ax.scatter(fov_idx, bias, s=15, alpha=0.7, edgecolors='black', linewidth=0.3)

    if len(fov_idx) > 2 and np.isfinite(drift_slope):
        z = np.polyfit(fov_idx, bias, 1)
        p_line = np.poly1d(z)
        ax.plot(fov_idx, p_line(fov_idx), 'r-', linewidth=1.5)
        ax.text(0.02, 0.95,
                f'slope = {drift_slope:.4f}\nr = {drift_r:.3f}\np = {drift_p:.2e}',
                transform=ax.transAxes, fontsize=8, va='top',
                bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))

    ax.axhline(0, color='grey', linestyle='--', linewidth=0.5)
    ax.set_xlabel('FOV Acquisition Index', fontsize=8)
    ax.set_ylabel('Relative Bias', fontsize=8)
    ax.set_title(title, fontsize=10, fontweight='bold')


def _draw_sd_barplot(ax, intercepts_df, title, highlight='none', constant=()):
    """Horizontal barplot of the SD of the random intercepts of the layers
    with a library-size response. The Pearson-residual layers are left out
    (their intercepts are in residual units). The layers named in constant
    give every cell the same library size and have no intercepts: they are
    rows below the bars, filled by a grey band."""
    lib_layers = _library_size_layers(intercepts_df)
    sd_per_layer = (
        intercepts_df[intercepts_df['layer'].isin(lib_layers)]
        .groupby('layer')['random_intercept']
        .std()
        .sort_values(ascending=False)
        .reset_index()
        .rename(columns={'random_intercept': 'sd'})
    )
    if sd_per_layer.empty:
        ax.text(0.5, 0.5, 'No data', ha='center', va='center',
                transform=ax.transAxes)
        ax.set_title(title)
        return

    constant = [l for l in constant if l not in set(sd_per_layer['layer'])]
    bar_y = np.arange(len(sd_per_layer))
    grey_y = np.arange(len(sd_per_layer), len(sd_per_layer) + len(constant))
    colors = [COLOR_NEGATIVE if l == highlight else COLOR_POSITIVE
              for l in sd_per_layer['layer']]
    ax.barh(bar_y, sd_per_layer['sd'],
            color=colors, edgecolor='black', linewidth=0.5, zorder=3)
    _grey_rows(ax, grey_y)
    ax.set_yticks(list(bar_y) + list(grey_y))
    ax.set_yticklabels(list(sd_per_layer['layer']) + list(constant))
    ax.set_ylim(len(bar_y) + len(grey_y) - 0.4, -0.6)
    ax.set_xlabel('SD of random intercepts (library-size layers)', fontsize=8)
    ax.set_title(title, fontsize=9, fontweight='bold')
    ax.tick_params(axis='y', labelsize=6)


def plot_drift_comparison(drift_comp_df, drift_intercepts_df,
                          intercepts_per_norm_df,
                          fov_centers_row=None, fov_centers_col=None,
                          constant=()):
    """
    Two-row figure comparing row-primary and column-primary FOV orderings.

    Each row contains 3 columns:
      - Left: rasterization schematic (FOV grid colored by acquisition order
        with arrows showing scan direction)
      - Center: drift scatter plot (relative bias vs FOV index with r, p, slope)
      - Right: SD of random intercepts per normalization for this FOV ordering

    Only generated for rasterized platforms (Xenium, MERSCOPE).

    Parameters
    ----------
    drift_comp_df : pd.DataFrame
        Drift comparison summary with columns: scan_direction, drift_pearson_r,
        drift_pearson_p, drift_slope.
    drift_intercepts_df : pd.DataFrame
        Per-FOV random intercepts for both orderings, with column
        'scan_direction' ('row' or 'col').
    intercepts_per_norm_df : pd.DataFrame
        Per-FOV random intercepts from the main batch effect analysis
        (all normalization layers), used for the SD barplot. Must have
        'layer' and 'random_intercept' columns.
    fov_centers_row : pd.DataFrame or None
        FOV center coordinates for row-primary ordering.
    fov_centers_col : pd.DataFrame or None
        FOV center coordinates for col-primary ordering.
    constant : sequence of str
        Layers that give every cell the same library size; grey rows of the
        SD barplot.

    Returns
    -------
    matplotlib.figure.Figure or None
    """
    if drift_comp_df is None or drift_comp_df.empty:
        return None
    if drift_intercepts_df is None or drift_intercepts_df.empty:
        return None

    fig, axes = plt.subplots(2, 3, figsize=(18, 10),
                              gridspec_kw={'width_ratios': [1, 1.8, 0.8]})

    for i, (direction, label, centers) in enumerate([
        ('row', 'Row-primary scan (horizontal)', fov_centers_row),
        ('col', 'Column-primary scan (vertical)', fov_centers_col),
    ]):
        row_data = drift_comp_df[drift_comp_df['scan_direction'] == direction]
        re_data = drift_intercepts_df[
            drift_intercepts_df['scan_direction'] == direction
        ]

        if row_data.empty or re_data.empty:
            for j in range(3):
                axes[i, j].text(0.5, 0.5, f'No data for {direction}',
                                ha='center', va='center',
                                transform=axes[i, j].transAxes)
            continue

        r_val = row_data.iloc[0]['drift_pearson_r']
        p_val = row_data.iloc[0]['drift_pearson_p']
        slope = row_data.iloc[0]['drift_slope']

        # Left: rasterization schematic
        _draw_raster_schematic(axes[i, 0], centers, direction,
                               f'{label}\n(FOV ordering)')

        # Center: drift scatter
        _draw_drift_scatter(axes[i, 1], re_data, r_val, p_val, slope,
                            f'{label}\n(Drift: r={r_val:.3f}, p={p_val:.2e})')

        # Right: SD barplot for this direction
        if intercepts_per_norm_df is not None and not intercepts_per_norm_df.empty:
            _draw_sd_barplot(axes[i, 2], intercepts_per_norm_df,
                             f'Intercept Variability\n({direction}-primary)',
                             constant=constant)
        else:
            axes[i, 2].text(0.5, 0.5, 'No normalization data',
                            ha='center', va='center',
                            transform=axes[i, 2].transAxes)

    fig.suptitle('FOV Signal Drift & Random Intercept Variability',
                 fontsize=12, fontweight='bold', y=1.01)
    if len(constant):
        fig.legend(handles=[_no_variability_handle()], loc='lower right',
                   bbox_to_anchor=(1.0, 0.0), frameon=False, fontsize=9)
        plt.tight_layout(rect=(0, 0.04, 1, 1))
    else:
        plt.tight_layout()
    return fig


# ============================================================================
# Section 2: Transformation figures
# ============================================================================

def plot_transformation_heatmap(summary_df, metric='binned_cv'):
    """Heatmap of a variance stabilization metric across norm x transform."""
    if summary_df is None or summary_df.empty:
        return None

    pivot = summary_df.pivot_table(
        index='normalization', columns='transformation',
        values=metric, aggfunc='median')

    row_order = [r for r in NORM_ORDER if r in pivot.index]
    col_order = [c for c in TRANSFORM_ORDER if c in pivot.columns]
    pivot = pivot.reindex(index=row_order, columns=col_order)

    fig, ax = plt.subplots(figsize=(max(6, len(col_order) * 0.9),
                                     max(4, len(row_order) * 0.5)))
    im = ax.imshow(pivot.values, aspect='auto', cmap='RdYlGn_r')
    ax.set_xticks(range(len(col_order)))
    ax.set_xticklabels(col_order, rotation=45, ha='right', fontsize=7)
    ax.set_yticks(range(len(row_order)))
    ax.set_yticklabels(row_order, fontsize=7)

    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            val = pivot.values[i, j]
            if np.isfinite(val):
                ax.text(j, i, f'{val:.2f}', ha='center', va='center', fontsize=6)

    plt.colorbar(im, ax=ax, shrink=0.8, label=metric)
    ax.set_title(f'Variance Stabilization: {metric}')
    plt.tight_layout()
    return fig


def plot_pc1_heatmap(corr_df):
    """Heatmap of PC1-mean correlation across norm x transform."""
    if corr_df is None or corr_df.empty:
        return None

    pivot = corr_df.pivot_table(
        index='normalization', columns='transformation',
        values='correlation', aggfunc='median')

    row_order = [r for r in NORM_ORDER if r in pivot.index]
    col_order = [c for c in TRANSFORM_ORDER if c in pivot.columns]
    pivot = pivot.reindex(index=row_order, columns=col_order)

    fig, ax = plt.subplots(figsize=(max(6, len(col_order) * 0.9),
                                     max(4, len(row_order) * 0.5)))
    im = ax.imshow(pivot.values, aspect='auto', cmap='RdYlGn_r',
                   vmin=0, vmax=1)
    ax.set_xticks(range(len(col_order)))
    ax.set_xticklabels(col_order, rotation=45, ha='right', fontsize=7)
    ax.set_yticks(range(len(row_order)))
    ax.set_yticklabels(row_order, fontsize=7)

    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            val = pivot.values[i, j]
            if np.isfinite(val):
                ax.text(j, i, f'{val:.2f}', ha='center', va='center', fontsize=6)

    plt.colorbar(im, ax=ax, shrink=0.8, label='Spearman r(mean, |PC1|)')
    ax.set_title('PC1-Mean Expression Correlation')
    plt.tight_layout()
    return fig


# ============================================================================
# Section 3: HVG (highly variable gene) Benchmark figures
# ============================================================================

def plot_hvg_vs_random(hvg_df):
    """
    HVG vs random gene set comparison.

    For each normalization method (rows) and HVG fraction (columns),
    shows a violin of the random gene set ARI values with the HVG ARI
    overlaid as a colored diamond.

    Parameters
    ----------
    hvg_df : pd.DataFrame
        HVG benchmark results with columns: layer, hvg_fraction,
        hvg_stability, random_stability_values (JSON string of individual
        random ARI scores).

    Returns
    -------
    matplotlib.figure.Figure or None
    """
    import json as _json

    if hvg_df is None or hvg_df.empty:
        return None
    if 'hvg_stability' not in hvg_df.columns or 'random_stability_values' not in hvg_df.columns:
        return None

    # Filter to rows that have both HVG and random data, exclude frac=1.0
    df = hvg_df.dropna(subset=['hvg_stability', 'random_stability_values']).copy()
    df = df[df['hvg_fraction'] < 1.0]
    if df.empty:
        return None

    # Parse JSON random values
    def _parse_random(val):
        if isinstance(val, str):
            try:
                return _json.loads(val)
            except Exception:
                return []
        return []

    df['random_values'] = df['random_stability_values'].apply(_parse_random)

    layers = sorted(df['layer'].unique())
    fractions = sorted(df['hvg_fraction'].unique())

    n_layers = len(layers)
    n_fracs = len(fractions)

    if n_layers == 0 or n_fracs == 0:
        return None

    # Create subplot grid: one row per normalization, one column per HVG fraction
    fig, axes = plt.subplots(
        n_layers, n_fracs,
        figsize=(max(3 * n_fracs, 6), max(2 * n_layers, 4)),
        squeeze=False, sharey=True
    )

    cmap = plt.colormaps['tab10']

    for i, layer in enumerate(layers):
        for j, frac in enumerate(fractions):
            ax = axes[i, j]
            row = df[(df['layer'] == layer) & (df['hvg_fraction'] == frac)]

            if row.empty:
                ax.text(0.5, 0.5, 'N/A', ha='center', va='center',
                        transform=ax.transAxes, fontsize=8, color='grey')
            else:
                row = row.iloc[0]
                rand_vals = row['random_values']
                hvg_val = row['hvg_stability']

                # Violin of random values
                if len(rand_vals) > 1:
                    parts = ax.violinplot(rand_vals, positions=[0], showmeans=False,
                                          showmedians=True, widths=0.6)
                    for pc in parts['bodies']:
                        pc.set_facecolor('#BBBBBB')
                        pc.set_alpha(0.7)
                    for key in ['cmins', 'cmaxes', 'cmedians', 'cbars']:
                        if key in parts:
                            parts[key].set_color('grey')
                elif len(rand_vals) == 1:
                    ax.scatter([0], rand_vals, color='#BBBBBB', s=30, zorder=2)

                # HVG diamond
                ax.scatter([0], [hvg_val], marker='D', color=cmap(i),
                           s=60, zorder=3, edgecolors='black', linewidth=0.5)

            ax.set_xticks([])

            # Column title (top row only)
            if i == 0:
                ax.set_title(f'{frac:.0%} HVG', fontsize=8)

            # Row label (first column only)
            if j == 0:
                ax.set_ylabel(layer, fontsize=7, rotation=0, ha='right',
                              va='center', labelpad=50)

    fig.suptitle('HVG vs Random Gene Set: Clustering Stability (ARI)',
                 fontsize=11, fontweight='bold', y=1.02)

    # Add a legend explaining the symbols
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='D', color='w', markerfacecolor='#4C72B0',
               markeredgecolor='black', markersize=8, label='HVG'),
        Line2D([0], [0], marker='s', color='w', markerfacecolor='#BBBBBB',
               markersize=8, label='Random gene sets'),
    ]
    fig.legend(handles=legend_elements, loc='lower center', ncol=2,
               fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.02))

    plt.tight_layout()
    return fig


def plot_hvg_benchmark_panels(hvg_df):
    """
    Side-by-side: (left) spatial coherence vs HVG fraction,
    (right) mean AUROC vs HVG fraction, grouped by normalization.
    """
    if hvg_df is None or hvg_df.empty:
        return None

    # Filter to needed columns
    needed_cols = {'hvg_fraction', 'layer'}
    has_coherence = 'spatial_coherence' in hvg_df.columns
    has_auroc = 'marker_auroc_mean' in hvg_df.columns

    if not has_coherence and not has_auroc:
        return None

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    # Get unique layers for coloring
    layers = sorted(hvg_df['layer'].unique())
    cmap = plt.colormaps['tab10']
    color_map = {l: cmap(i) for i, l in enumerate(layers)}

    # ---- Left: Spatial Coherence ----
    ax = axes[0]
    if has_coherence:
        for layer in layers:
            sub = hvg_df[hvg_df['layer'] == layer].sort_values('hvg_fraction')
            sub = sub.dropna(subset=['spatial_coherence'])
            if not sub.empty:
                ax.plot(sub['hvg_fraction'], sub['spatial_coherence'],
                        'o-', color=color_map[layer], label=layer,
                        markersize=5, linewidth=1.2)
        ax.set_xlabel('HVG Fraction')
        ax.set_ylabel('Spatial Coherence')
        ax.set_title('Clustering Spatial Coherence')
        ax.legend(fontsize=6, ncol=2, loc='best')
    else:
        ax.text(0.5, 0.5, 'No spatial coherence data', ha='center',
                va='center', transform=ax.transAxes)
        ax.set_title('Clustering Spatial Coherence')

    # ---- Right: Marker AUROC ----
    ax = axes[1]
    if has_auroc:
        for layer in layers:
            sub = hvg_df[hvg_df['layer'] == layer].sort_values('hvg_fraction')
            sub = sub.dropna(subset=['marker_auroc_mean'])
            if not sub.empty:
                ax.plot(sub['hvg_fraction'], sub['marker_auroc_mean'],
                        's-', color=color_map[layer], label=layer,
                        markersize=5, linewidth=1.2)
        ax.set_xlabel('HVG Fraction')
        ax.set_ylabel('Mean AUROC')
        ax.set_title('Mean AUROC of Marker Gene Discriminability')
        ax.legend(fontsize=6, ncol=2, loc='best')
    else:
        ax.text(0.5, 0.5, 'No AUROC data', ha='center',
                va='center', transform=ax.transAxes)
        ax.set_title('Mean AUROC of Marker Gene Discriminability')

    plt.tight_layout()
    return fig


# ============================================================================
# Section 4: Annotation agreement figure
# ============================================================================

def plot_ari_heatmap(ari_df):
    """Heatmap of pairwise ARI between normalization methods."""
    if ari_df is None or ari_df.empty:
        return None

    fig, ax = plt.subplots(figsize=(max(6, len(ari_df.columns) * 0.7),
                                     max(5, len(ari_df.index) * 0.6)))
    im = ax.imshow(ari_df.values.astype(float), aspect='auto',
                   cmap='YlOrRd', vmin=0, vmax=1)
    ax.set_xticks(range(len(ari_df.columns)))
    ax.set_xticklabels(ari_df.columns, rotation=45, ha='right', fontsize=7)
    ax.set_yticks(range(len(ari_df.index)))
    ax.set_yticklabels(ari_df.index, fontsize=7)

    for i in range(ari_df.shape[0]):
        for j in range(ari_df.shape[1]):
            val = float(ari_df.values[i, j])
            if np.isfinite(val):
                ax.text(j, i, f'{val:.2f}', ha='center', va='center', fontsize=6)

    plt.colorbar(im, ax=ax, shrink=0.8, label='ARI')
    ax.set_title('Cell Type Annotation Agreement (Pairwise ARI)')
    plt.tight_layout()
    return fig


# ============================================================================
# Decision summary (the output of the decision layer)
# ----------------------------------------------------------------------------
# Applies the recommendation bands of Supplementary Table 1 of the manuscript
# to the dataset's own diagnostics and positions them against the values of
# the benchmark slides. Seven blocks, each computed from files the run already
# writes; a block whose inputs the run did not write (for example the HVG
# benchmark under skip_hvg_bench = true) is reported as "not computed" with
# the reason, never silently dropped. The result is written to
# decision_summary.csv beside the report and rendered as the first section of
# the report. The Supplementary Table 1 constants live in decision_bands.json;
# the benchmark values live in reference/benchmark_reference_<date>.csv,
# produced by the BISTRO-benchmark repository and shipped here.
# ============================================================================

import json
import math
import re

_HERE = os.path.dirname(os.path.abspath(__file__))
BANDS_PATH = os.path.join(_HERE, 'decision_bands.json')
REFERENCE_DIR = os.path.normpath(os.path.join(_HERE, '..', '..', 'reference'))

REFERENCE_COLUMNS = ['dataset', 'platform', 'layer', 'transformation',
                     'hvg_fraction', 'metric', 'value', 'ci_lower', 'ci_upper',
                     'bistro_commit', 'cohort_date']
SUMMARY_COLUMNS = ['block', 'quantity', 'dataset_value', 'benchmark_median',
                   'benchmark_min', 'benchmark_max', 'percentile_rank', 'band',
                   'evidence_class', 'recommendation', 'reference_version']
RAW_LAYER = 'none'
BLOCK_NAMES = [
    '1 FOV drift',
    '2 Residual FOV effect by normalization',
    '3 Variance stabilization',
    '4 Normalization by goal',
    '5 HVG threshold',
    '6 Caveat',
    '7 Spatial niches',
]
# What the diagnostics of each block measure, written next to the band in
# decision_summary.csv (column evidence_class) and shown in the report.
# 'statistical': a property of the data representation itself, before any
# clustering or annotation (blocks 1 to 3). 'internal': the internal
# consistency of a pipeline or the agreement between pipelines, measured
# without any independent observation of the tissue (blocks 4 to 6 and the
# continuity, agreement and FOV rows of block 7). 'external': agreement with
# an independent observation of the same tissue supplied by the user (the
# enrichment of the spatial niches within region annotations, block 7). The
# class is written per row; a block's entry here is its default, which the
# enrichment rows of block 7 override. Only the external rows bear on
# biological correctness, to the extent of the reference supplied.
EVIDENCE_CLASS = {
    '1 FOV drift': 'statistical',
    '2 Residual FOV effect by normalization': 'statistical',
    '3 Variance stabilization': 'statistical',
    '4 Normalization by goal': 'internal',
    '5 HVG threshold': 'internal',
    '6 Caveat': 'internal',
    '7 Spatial niches': 'internal',
}
# Label of a block whose rows do not all carry the block's default class.
BLOCK_CLASS_LABEL = {
    '7 Spatial niches': 'internal; external for the enrichment rows',
}
# Niche diagnostics: column of the niche summary -> metric name. The setting
# is appended to the name, e.g. niche_chaos[l0.8,r0.8] (lambda, resolution).
NICHE_METRICS = {
    'n_niches': 'n_niches',
    'chaos': 'niche_chaos',
    'nmi_region': 'niche_nmi_region',
    'max_enrichment': 'niche_max_enrichment',
    'nmi_fov_region': 'niche_nmi_fov_region',
    'mean_ari_vs_others': 'niche_mean_ari_vs_others',
}
DATASET_COLOR = '#c0392b'
BENCHMARK_COLOR = '#7f8c8d'


def canonical_layer(name):
    """
    Map a layer name onto the dotted normalization names of NORM_ORDER.

    The batch-effect summary, the random intercepts and the HVG checkpoint
    file names write the SpaNorm layers with a hyphen (spanorm-logpac); the
    transformation summary, the pathway tables and the annotation agreement
    matrix write them with a dot (spanorm.logpac). The decision summary uses
    the dotted form everywhere.
    """
    return str(name).replace('spanorm-', 'spanorm.')


def load_bands(path=None):
    """Read the Supplementary Table 1 constants from decision_bands.json."""
    with open(path or BANDS_PATH) as fh:
        return json.load(fh)


def _find_input(results_dir, subdir, pattern, also_skip=()):
    """
    Locate one input CSV of the run: first at results_dir/subdir/pattern, then
    directly under results_dir, then anywhere below it. Files under a
    checkpoints or tmp directory are never taken, because those hold per-layer
    intermediates with the same suffixes; nor are files under a folder named
    in also_skip (the niche folder holds its own pairwise ARI matrices).
    """
    candidates = (glob(os.path.join(results_dir, subdir, pattern))
                  + glob(os.path.join(results_dir, pattern))
                  + glob(os.path.join(results_dir, '**', pattern),
                         recursive=True))
    for path in sorted(candidates):
        # the folders below results_dir, so that a run stored under a path
        # that itself contains a folder named tmp is still read
        parts = os.path.normpath(os.path.relpath(path, results_dir)).split(os.sep)
        if 'checkpoints' in parts or 'tmp' in parts:
            continue
        if any(folder in parts[:-1] for folder in also_skip):
            continue
        return path
    return None


def resolve_pathway_dir(results_dir, pathway_dir=None):
    """
    The pathway tables are published beside the evaluation tree, not inside
    it (output_folder_path/pathway/). Accept an explicit directory, else look
    under results_dir, else beside it.
    """
    if pathway_dir:
        return pathway_dir
    inside = os.path.join(results_dir, 'pathway')
    if os.path.isdir(inside):
        return inside
    parent = os.path.dirname(os.path.abspath(results_dir.rstrip(os.sep)))
    return os.path.join(parent, 'pathway')


# ----------------------------------------------------------------------------
# Stages of a run
# ----------------------------------------------------------------------------
# The workflow passes its skip flags and the lists it resolved (normalization
# layers, HVG fractions, annotation fractions). A stage skipped by
# configuration is reported as not computed with that reason, in the report
# sections, in the decision summary and in stages_computed.json, and its files
# are never read: the run folder may hold files of an earlier configuration
# (restore_published, a previous full run). Without the flags the stages are
# inferred from the files found, and the JSON records that the flags were not
# passed. The "missing input" texts are shared with collect_run_metrics so that
# the decision summary and the JSON always give the same reason.

STAGES = [
    ('batch_effect', 'FOV batch-effect evaluation', 'skip_batch_effect'),
    ('transformation', 'Variance stabilization analysis', None),
    ('hvg_benchmark', 'HVG selection benchmark', 'skip_hvg_bench'),
    ('annotation', 'Cell-type annotation (InSituType)', 'skip_annotation'),
    ('annotation_agreement', 'Annotation agreement', 'skip_annotation'),
    ('pathway', 'Pathway analysis of the selected HVGs', 'skip_pathway'),
    ('niche', 'Spatial niche identification (BANKSY)', 'skip_niche'),
]
STAGE_LABELS = {key: label for key, label, _ in STAGES}
MISSING_INPUT = {
    'batch_effect': 'no *_batch_effect_summary.csv under the evaluation folder',
    'transformation': 'no *_transformation_summary.csv under the evaluation folder',
    'hvg_benchmark': ('no hvg_benchmark/checkpoints/*.csv under the evaluation '
                      'folder (the HVG benchmark was skipped or did not finish)'),
    'annotation': 'no annotation/*_annotation.csv beside the evaluation folder',
    'annotation_agreement': ('no *_pairwise_ari_*.csv under the evaluation '
                             'folder (the annotation step was skipped)'),
    'pathway': ('no pathway_analysis_top_<fraction>_HVG_Hallmarks.csv in the '
                'pathway folder (the pathway step was skipped)'),
    'niche': ('no niche/*_niche_summary_*.csv under the evaluation folder '
              '(the niche step was skipped)'),
}
SECTION_NAMES = ['1. FOV Batch Effect Evaluation',
                 '2. Variance Stabilization Analysis',
                 '3. HVG Selection Benchmark',
                 '4. Cell Type Annotation Agreement']


def parse_flag(value):
    """'true'/'false' in any case, 1/0, or '' (not given) -> True/False/None."""
    if value is None or isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in ('', 'none', 'null'):
        return None
    if text in ('true', 't', 'yes', 'y', '1'):
        return True
    if text in ('false', 'f', 'no', 'n', '0'):
        return False
    raise ValueError(f'not a boolean flag: {value!r}')


def parse_list(value):
    """Space-separated list -> list of strings; empty or None -> None."""
    if value is None:
        return None
    if isinstance(value, (list, tuple)):
        items = [str(v) for v in value]
    else:
        items = str(value).split()
    return items if items else None


def skipped_reason(flag_name):
    return f'skipped by configuration ({flag_name} = true)'


def resolve_stages(results_dir, config=None, pathway_dir=None):
    """
    Which stage of the run was computed, which was skipped by configuration
    and which left no files.

    config maps skip_hvg_bench, skip_annotation, skip_pathway,
    skip_batch_effect and skip_niche to True, False or None (None: the flag
    was not passed and the stage is inferred from its files). Returns {stage: {'label', 'skipped', 'computed',
    'reason', 'source'}} in the order of STAGES.
    """
    config = config or {}
    pdir = resolve_pathway_dir(results_dir, pathway_dir)
    parent = os.path.dirname(os.path.abspath(results_dir.rstrip(os.sep)))
    found = {}
    found['batch_effect'] = _find_input(results_dir, 'batch_effect',
                                        '*_batch_effect_summary.csv')
    found['transformation'] = _find_input(results_dir, 'transformation',
                                          '*_transformation_summary.csv')
    checkpoints = sorted(glob(os.path.join(results_dir, 'hvg_benchmark',
                                           'checkpoints', '*.csv')))
    found['hvg_benchmark'] = os.path.dirname(checkpoints[0]) if checkpoints else None
    annotations = sorted(glob(os.path.join(parent, 'annotation', '*_annotation.csv')))
    found['annotation'] = os.path.dirname(annotations[0]) if annotations else None
    found['annotation_agreement'] = _find_input(results_dir, 'annotation_agreement',
                                                '*_pairwise_ari_*.csv',
                                                also_skip=('niche',))
    pathway_tables = sorted(glob(os.path.join(
        pdir, 'pathway_analysis_top_*_HVG_Hallmarks.csv')))
    found['pathway'] = pdir if pathway_tables else None
    niche_summaries = sorted(glob(os.path.join(results_dir, 'niche',
                                               '*_niche_summary_*.csv')))
    found['niche'] = os.path.dirname(niche_summaries[0]) if niche_summaries else None

    stages = {}
    for key, label, flag in STAGES:
        flag_value = config.get(flag) if flag else None
        skipped = bool(flag_value)
        if skipped:
            computed, reason, source = False, skipped_reason(flag), None
        elif found[key] is not None:
            computed, reason, source = True, None, found[key]
        elif key == 'annotation' and flag_value is False:
            # the workflow ran it; its files live outside the evaluation tree
            # under the folder the config names, which may not be annotation/
            computed, reason, source = True, None, None
        else:
            computed, source = False, None
            reason = MISSING_INPUT[key]
            if flag and flag_value is None:
                reason += ' [inferred from the files: the workflow did not pass its flags]'
        stages[key] = {'label': label, 'skipped': skipped, 'computed': computed,
                       'reason': reason, 'source': source}
    return stages


def _not_computed_notice(reason):
    return f'<p style="color:#b26a00"><b>Not computed.</b> {reason}.</p>\n'


def _bias_shift_pct(n_fov, slope):
    """End-to-end bias shift, 100 x (exp((N_FOV - 1) x |slope|) - 1), the
    formula of Supplementary Table 1: the fitted difference between the last
    and the first FOV, with the slope of the FOV random intercept u_j on the
    FOV index. The batch-effect stage writes it as bias_shift_pct and the
    decision summary reads that column; this function is the fallback for a
    summary without the column, whose drift_slope is the slope of the
    relative bias."""
    if n_fov is None or slope is None or not np.isfinite(slope) \
            or not np.isfinite(n_fov):
        return np.nan
    return 100.0 * (math.exp((n_fov - 1) * abs(float(slope))) - 1.0)


def _read_ari_matrix(path):
    """The pairwise ARI matrix of the annotation agreement step, with the
    layer names canonicalized."""
    ari = pd.read_csv(path, index_col=0)
    ari.index = [canonical_layer(i) for i in ari.index]
    ari.columns = [canonical_layer(c) for c in ari.columns]
    return ari


def _mean_ari_against_others(ari, layer):
    """Mean ARI of one layer against every other layer of the matrix (the
    diagonal left out); NaN when no partner has a value."""
    others = [c for c in ari.columns if c != layer]
    vals = pd.to_numeric(ari.loc[layer, others], errors='coerce').dropna()
    return float(vals.mean()) if len(vals) else np.nan


def collect_run_metrics(results_dir, pathway_dir=None, dataset_name=None,
                        z_flag=1.5, skipped=None, fov_signals=None,
                        hvg_threshold=None):
    """
    Gather the quantities the decision summary needs from the files a run
    writes, in the long format of the reference table.

    Returns (metrics, inputs). metrics has the columns dataset, platform,
    layer, transformation, hvg_fraction, metric, value, ci_lower, ci_upper,
    one row per quantity. inputs maps each input group to a dict with
    'found' (bool), 'path' and 'reason', so that a block can say which file
    was used or why it could not be computed. The metrics are:

      tau2_none, drift_r, drift_p, drift_slope,
      bias_shift_pct, n_fov            from the batch-effect summary, for the
                                       raw-counts layer (bias_shift_pct and
                                       n_fov are read from its row)
      response_class, fit_status       per layer, as numeric codes
                                       (RESPONSE_CLASS_CODES, FIT_STATUS_CODES)
      delta_bic, lrt_p, icc_reml,
      shrinkage_factor                 per fitted layer; icc_reml, the FOV
                                       variance share, carries its bootstrap
                                       interval in ci_lower and ci_upper. A
                                       constant-sum or failed layer has no
                                       such row.
      binned_cv                        from the transformation summary, per
                                       normalization and transformation
      spatial_coherence, marker_auroc,
      delta_ari_hvg_random             from the HVG benchmark checkpoints,
                                       per layer and HVG fraction
      pathway_neutrality               from the Hallmark pathway tables, per
                                       method and HVG fraction: the share of
                                       Hallmark gene sets for which the
                                       method's overlap is flagged (|z| above
                                       z_flag, z across methods within the
                                       fraction); lower is more neutral
      mean_ari_vs_others               from the annotation agreement matrix,
                                       per layer: mean pairwise ARI against
                                       the other methods
      n_niches, niche_chaos,
      niche_nmi_region,
      niche_max_enrichment,
      niche_nmi_fov_region,
      niche_mean_ari_vs_others         from the niche summaries and the mean
                                       ARI table of the niche step, per layer
                                       and setting; the setting is part of
                                       the metric name (niche_chaos[l0.8,r0.8]:
                                       lambda 0.8, resolution 0.8) and
                                       hvg_fraction is hvg_threshold

    skipped maps an input group ('batch_effect', 'hvg_benchmark', 'pathway',
    'annotation_agreement', 'niche') to the reason the run skipped it; such a
    group is reported as not found with that reason and its files are not
    read.

    fov_signals: False when the run did not compute the per-FOV signal
    diagnostic; its summary is then not looked up. Otherwise the path of
    *_signal_drift_summary.csv, when the batch-effect folder holds one, is
    recorded in inputs['batch_effect']['signals_path'].

    The same function builds the reference table (BISTRO-benchmark,
    reference/build_reference.py), so the dataset and the benchmark are
    always computed by one implementation.
    """
    rows = []
    inputs = {}
    skipped = dict(skipped or {})
    dataset = dataset_name
    platform = None

    def add(metric, value, layer=None, transformation=None, hvg_fraction=None,
            ci_lower=None, ci_upper=None):
        rows.append({
            'layer': layer, 'transformation': transformation,
            'hvg_fraction': hvg_fraction, 'metric': metric,
            'value': np.nan if value is None else float(value),
            'ci_lower': np.nan if ci_lower is None else float(ci_lower),
            'ci_upper': np.nan if ci_upper is None else float(ci_upper)})

    # ---- batch effect -------------------------------------------------------
    if 'batch_effect' in skipped:
        summary_path = intercepts_path = fov_summary_path = None
    else:
        summary_path = _find_input(results_dir, 'batch_effect',
                                   '*_batch_effect_summary.csv')
        intercepts_path = _find_input(results_dir, 'batch_effect',
                                      '*_random_intercepts.csv')
        fov_summary_path = _find_input(results_dir, 'batch_effect',
                                       '*_fov_summary.csv')
    if 'batch_effect' in skipped:
        inputs['batch_effect'] = {
            'found': False, 'path': None, 'reason': skipped['batch_effect']}
    elif summary_path is None:
        inputs['batch_effect'] = {
            'found': False, 'path': None,
            'reason': MISSING_INPUT['batch_effect']}
    else:
        summ = pd.read_csv(summary_path)
        summ['layer'] = summ['layer'].map(canonical_layer)
        summ = layer_classes(summ)
        if dataset is None and 'dataset' in summ.columns:
            dataset = str(summ['dataset'].iloc[0])
        if 'technology' in summ.columns:
            platform = str(summ['technology'].iloc[0])
        raw = summ[summ['layer'] == RAW_LAYER]
        if raw.empty:
            inputs['batch_effect'] = {
                'found': False, 'path': summary_path,
                'reason': (f'{os.path.basename(summary_path)} has no row for '
                           f'the raw-counts layer "{RAW_LAYER}"')}
        else:
            raw = raw.iloc[0]
            inputs['batch_effect'] = {'found': True, 'path': summary_path,
                                      'reason': None}
            if fov_signals is not False:
                inputs['batch_effect']['signals_path'] = _find_input(
                    results_dir, 'batch_effect', '*_signal_drift_summary.csv')
            # FOVs in the model: from the row. A summary without n_fov falls
            # back on the intercepts table.
            n_fov = raw.get('n_fov')
            if n_fov is None or not np.isfinite(n_fov):
                n_fov = None
                if intercepts_path is not None:
                    ints = pd.read_csv(intercepts_path)
                    if 'layer' in ints.columns:
                        per_layer = ints['layer'].map(canonical_layer)
                        n_raw = int((per_layer == RAW_LAYER).sum())
                        n_fov = n_raw if n_raw > 0 else int(ints['fov'].nunique())
                if n_fov is None and fov_summary_path is not None:
                    n_fov = int(len(pd.read_csv(fov_summary_path)))
            # End-to-end bias shift: read from the row, not recomputed.
            if 'bias_shift_pct' in summ.columns:
                shift = raw.get('bias_shift_pct')
            else:
                shift = _bias_shift_pct(n_fov, raw.get('drift_slope'))
            add('tau2_none', raw.get('var_random_intercept_reml'),
                layer=RAW_LAYER, ci_lower=raw.get('var_ci_lower'),
                ci_upper=raw.get('var_ci_upper'))
            add('drift_r', raw.get('drift_pearson_r'), layer=RAW_LAYER)
            add('drift_p', raw.get('drift_pearson_p'), layer=RAW_LAYER)
            add('drift_slope', raw.get('drift_slope'), layer=RAW_LAYER)
            add('n_fov', n_fov, layer=RAW_LAYER)
            add('bias_shift_pct', shift, layer=RAW_LAYER)
            for _, r in summ.iterrows():
                add('response_class',
                    RESPONSE_CLASS_CODES.get(r['response_class']),
                    layer=r['layer'])
                add('fit_status',
                    FIT_STATUS_CODES.get(_status_key(r['fit_status'])),
                    layer=r['layer'])
                if not r['fitted']:
                    continue
                add('delta_bic', r.get('delta_bic'), layer=r['layer'])
                add('lrt_p', r.get('lrt_pvalue'), layer=r['layer'])
                if 'icc_reml' in summ.columns:
                    add('icc_reml', r.get('icc_reml'), layer=r['layer'],
                        ci_lower=r.get('icc_ci_lower'),
                        ci_upper=r.get('icc_ci_upper'))
                if 'shrinkage_factor' in summ.columns:
                    add('shrinkage_factor', r.get('shrinkage_factor'),
                        layer=r['layer'])

    # ---- transformation -----------------------------------------------------
    trans_path = _find_input(results_dir, 'transformation',
                             '*_transformation_summary.csv')
    if trans_path is None:
        inputs['transformation'] = {
            'found': False, 'path': None,
            'reason': MISSING_INPUT['transformation']}
    else:
        trans = pd.read_csv(trans_path)
        inputs['transformation'] = {'found': True, 'path': trans_path,
                                    'reason': None}
        if 'binned_cv' in trans.columns:
            for _, r in trans.iterrows():
                add('binned_cv', r['binned_cv'],
                    layer=canonical_layer(r['normalization']),
                    transformation=str(r['transformation']))

    # ---- HVG benchmark ------------------------------------------------------
    if 'hvg_benchmark' in skipped:
        hvg_files = []
    else:
        hvg_files = sorted(glob(os.path.join(results_dir, 'hvg_benchmark',
                                             'checkpoints', '*.csv')))
        if not hvg_files:
            hvg_files = sorted(f for f in glob(
                os.path.join(results_dir, '**', 'hvg_benchmark', 'checkpoints',
                             '*.csv'), recursive=True))
    if 'hvg_benchmark' in skipped:
        inputs['hvg_benchmark'] = {
            'found': False, 'path': None, 'reason': skipped['hvg_benchmark']}
    elif not hvg_files:
        inputs['hvg_benchmark'] = {
            'found': False, 'path': None,
            'reason': MISSING_INPUT['hvg_benchmark']}
    else:
        frames = []
        for f in hvg_files:
            try:
                frames.append(pd.read_csv(f))
            except Exception:
                continue
        hvg = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
        if hvg.empty or 'hvg_fraction' not in hvg.columns:
            inputs['hvg_benchmark'] = {
                'found': False, 'path': os.path.dirname(hvg_files[0]),
                'reason': 'the HVG benchmark checkpoints could not be read'}
        else:
            inputs['hvg_benchmark'] = {
                'found': True, 'path': os.path.dirname(hvg_files[0]),
                'reason': None}
            name_col = 'normalization' if 'normalization' in hvg.columns else 'layer'
            hvg['layer_c'] = hvg[name_col].map(canonical_layer)
            hvg['hvg_fraction'] = hvg['hvg_fraction'].astype(float)
            hvg = hvg.drop_duplicates(subset=['layer_c', 'hvg_fraction'],
                                      keep='last')
            if platform is None and 'technology' in hvg.columns:
                platform = str(hvg['technology'].iloc[0])
            if dataset is None and 'dataset' in hvg.columns:
                dataset = str(hvg['dataset'].iloc[0])
            for _, r in hvg.iterrows():
                frac = float(r['hvg_fraction'])
                if 'spatial_coherence' in hvg.columns and pd.notna(r['spatial_coherence']):
                    add('spatial_coherence', r['spatial_coherence'],
                        layer=r['layer_c'], hvg_fraction=frac)
                if 'marker_auroc_mean' in hvg.columns and pd.notna(r['marker_auroc_mean']):
                    add('marker_auroc', r['marker_auroc_mean'],
                        layer=r['layer_c'], hvg_fraction=frac)
                if (frac < 1.0 and 'hvg_stability' in hvg.columns
                        and 'random_stability_mean' in hvg.columns
                        and pd.notna(r['hvg_stability'])
                        and pd.notna(r['random_stability_mean'])):
                    add('delta_ari_hvg_random',
                        float(r['hvg_stability']) - float(r['random_stability_mean']),
                        layer=r['layer_c'], hvg_fraction=frac)

    # ---- pathway neutrality -------------------------------------------------
    pdir = resolve_pathway_dir(results_dir, pathway_dir)
    pw_files = [] if 'pathway' in skipped else sorted(glob(
        os.path.join(pdir, 'pathway_analysis_top_*_HVG_Hallmarks.csv')))
    if 'pathway' in skipped:
        inputs['pathway'] = {
            'found': False, 'path': None, 'reason': skipped['pathway']}
    elif not pw_files:
        inputs['pathway'] = {
            'found': False, 'path': None,
            'reason': MISSING_INPUT['pathway']}
    else:
        inputs['pathway'] = {'found': True, 'path': pdir, 'reason': None}
        for f in pw_files:
            m = re.search(r'pathway_analysis_top_([0-9.]+)_HVG_Hallmarks\.csv$', f)
            frac = float(m.group(1)) if m else np.nan
            if not np.isfinite(frac) or frac >= 1.0:
                # at 100 percent HVG every method keeps every gene, so the
                # overlap is identical across methods and no z-score exists
                continue
            try:
                pw = pd.read_csv(f)
            except Exception:
                continue
            needed = {'gs_name', 'percentage_overlap', 'method'}
            if not needed.issubset(pw.columns):
                continue
            pivot = pw.pivot_table(index='gs_name', columns='method',
                                   values='percentage_overlap', aggfunc='mean')
            # a (gene set, method) pair absent from the table kept no gene of
            # that set
            pivot = pivot.fillna(0.0)
            # a gene set retained in the same share by every method has no
            # z-score; its spread decides, because the floating-point
            # standard deviation of equal values need not be exactly zero
            spread = pivot.max(axis=1) - pivot.min(axis=1)
            sd = pivot.std(axis=1).where(spread > 0)
            z = pivot.sub(pivot.mean(axis=1), axis=0).div(sd, axis=0)
            defined = z.notna().sum(axis=0)
            flagged = (z.abs() > z_flag).sum(axis=0)
            for method in pivot.columns:
                if defined[method] == 0:
                    continue
                add('pathway_neutrality', flagged[method] / defined[method],
                    layer=canonical_layer(method), hvg_fraction=frac)

    # ---- annotation agreement -----------------------------------------------
    ari_path = None if 'annotation_agreement' in skipped else _find_input(
        results_dir, 'annotation_agreement', '*_pairwise_ari_*.csv',
        also_skip=('niche',))
    if 'annotation_agreement' in skipped:
        inputs['annotation_agreement'] = {
            'found': False, 'path': None,
            'reason': skipped['annotation_agreement']}
    elif ari_path is None:
        inputs['annotation_agreement'] = {
            'found': False, 'path': None,
            'reason': MISSING_INPUT['annotation_agreement']}
    else:
        ari = _read_ari_matrix(ari_path)
        inputs['annotation_agreement'] = {'found': True, 'path': ari_path,
                                          'reason': None}
        for layer in ari.index:
            value = _mean_ari_against_others(ari, layer)
            if np.isfinite(value):
                add('mean_ari_vs_others', value, layer=layer)

    # ---- spatial niches -----------------------------------------------------
    niche_files = [] if 'niche' in skipped else sorted(glob(os.path.join(
        results_dir, 'niche', '*_niche_summary_*.csv')))
    if 'niche' in skipped:
        inputs['niche'] = {'found': False, 'path': None,
                           'reason': skipped['niche']}
    elif not niche_files:
        inputs['niche'] = {'found': False, 'path': None,
                           'reason': MISSING_INPUT['niche']}
    else:
        niche = pd.concat([pd.read_csv(f) for f in niche_files],
                          ignore_index=True)
        niche_dir = os.path.dirname(niche_files[0])
        mean_ari_files = sorted(glob(os.path.join(niche_dir, '*_niche_mean_ari.csv')))
        if mean_ari_files:
            mean_ari = pd.read_csv(mean_ari_files[0])
            niche = niche.merge(
                mean_ari[['layer', 'lambda', 'resolution', 'mean_ari_vs_others']],
                on=['layer', 'lambda', 'resolution'], how='left')
        notes = niche['regions_note'].dropna().astype(str) \
            if 'regions_note' in niche.columns else pd.Series(dtype=str)
        notes = sorted(set(n for n in notes if n.strip()))
        settings = sorted(set(zip(niche['lambda'].astype(float),
                                  niche['resolution'].astype(float))))
        inputs['niche'] = {'found': True, 'path': niche_dir, 'reason': None,
                           'settings': settings,
                           'regions_note': '; '.join(notes)}
        for _, r in niche.iterrows():
            tag = f"[l{float(r['lambda'])},r{float(r['resolution'])}]"
            for column, metric in NICHE_METRICS.items():
                if column in niche.columns and pd.notna(r[column]):
                    add(metric + tag, r[column], layer=canonical_layer(r['layer']),
                        hvg_fraction=hvg_threshold)

    metrics = pd.DataFrame(rows, columns=['layer', 'transformation',
                                          'hvg_fraction', 'metric', 'value',
                                          'ci_lower', 'ci_upper'])
    metrics.insert(0, 'platform', platform)
    metrics.insert(0, 'dataset', dataset)
    return metrics, inputs


# ----------------------------------------------------------------------------
# Reference table
# ----------------------------------------------------------------------------

def find_default_reference():
    """The newest reference/benchmark_reference_<date>.csv shipped in the
    repository, or None."""
    paths = sorted(glob(os.path.join(REFERENCE_DIR, 'benchmark_reference_*.csv')))
    return paths[-1] if paths else None


def load_reference(path):
    """
    Read a benchmark reference table and describe its version.

    Returns (reference, version): the table as a DataFrame with the
    REFERENCE_COLUMNS, or None when the path is missing or malformed, and a
    one-line version string built from the sidecar <table>.json when it
    exists (slides, cohort, status) or from the file name otherwise.
    """
    if not path or not os.path.exists(path):
        return None, 'no reference table'
    try:
        ref = pd.read_csv(path)
    except Exception as exc:
        return None, f'{os.path.basename(path)} unreadable ({type(exc).__name__})'
    missing = [c for c in REFERENCE_COLUMNS if c not in ref.columns]
    if missing:
        return None, (f'{os.path.basename(path)} lacks the columns '
                      f'{", ".join(missing)}')
    for col in ('layer', 'transformation', 'cohort_date', 'bistro_commit'):
        ref[col] = ref[col].where(ref[col].notna(), None)
        ref[col] = ref[col].map(lambda v: None if v is None else str(v))
    ref['hvg_fraction'] = pd.to_numeric(ref['hvg_fraction'], errors='coerce')
    ref['value'] = pd.to_numeric(ref['value'], errors='coerce')
    version = os.path.basename(path)
    sidecar = os.path.splitext(path)[0] + '.json'
    if os.path.exists(sidecar):
        try:
            with open(sidecar) as fh:
                meta = json.load(fh)
            bits = []
            if meta.get('n_slides'):
                bits.append(f"{meta['n_slides']} slides")
            if meta.get('cohort'):
                bits.append(f"cohort {meta['cohort']}")
            if meta.get('status'):
                bits.append(str(meta['status']))
            if bits:
                version += ' (' + ', '.join(bits) + ')'
        except Exception:
            pass
    else:
        cohorts = sorted(set(c for c in ref['cohort_date'] if c))
        if cohorts:
            version += ' (cohort ' + ', '.join(cohorts) + ')'
    return ref, version


def _ref_series(ref, metric, layer=None, transformation=None,
                hvg_fraction=None, agg='median'):
    """
    One value per benchmark slide for a metric, optionally restricted to a
    layer, a transformation and one HVG fraction (or a list of fractions,
    which are then aggregated per slide with `agg`). Returns an empty Series
    when there is no reference.
    """
    if ref is None:
        return pd.Series(dtype=float)
    sel = ref[ref['metric'] == metric]
    if layer is not None:
        sel = sel[sel['layer'] == layer]
    if transformation is not None:
        sel = sel[sel['transformation'] == transformation]
    if hvg_fraction is not None:
        fracs = ([hvg_fraction] if np.isscalar(hvg_fraction)
                 else list(hvg_fraction))
        keep = np.zeros(len(sel), dtype=bool)
        fr = sel['hvg_fraction'].to_numpy(dtype=float)
        for f in fracs:
            keep |= np.isclose(fr, float(f), atol=1e-6)
        sel = sel[keep]
    sel = sel.dropna(subset=['value'])
    if sel.empty:
        return pd.Series(dtype=float)
    return sel.groupby('dataset')['value'].agg(agg)


def _position(value, ref_values):
    """Benchmark median, min, max and the percentile rank of a dataset value
    (share of benchmark slides below it, in percent)."""
    out = {'benchmark_median': np.nan, 'benchmark_min': np.nan,
           'benchmark_max': np.nan, 'percentile_rank': np.nan}
    vals = np.asarray(pd.Series(ref_values).dropna(), dtype=float)
    if vals.size == 0:
        return out
    out['benchmark_median'] = float(np.median(vals))
    out['benchmark_min'] = float(vals.min())
    out['benchmark_max'] = float(vals.max())
    if value is not None and np.isfinite(value):
        out['percentile_rank'] = float(100.0 * np.mean(vals < value))
    return out


def _metric_value(metrics, metric, layer=None, transformation=None,
                  hvg_fraction=None):
    sel = metrics[metrics['metric'] == metric]
    if layer is not None:
        sel = sel[sel['layer'] == layer]
    if transformation is not None:
        sel = sel[sel['transformation'] == transformation]
    if hvg_fraction is not None:
        sel = sel[np.isclose(sel['hvg_fraction'].astype(float), hvg_fraction,
                             atol=1e-6)]
    return sel


def _fmt(v, digits=3):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return 'n/a'
    if isinstance(v, (int, np.integer)):
        return f'{v:,}'
    av = abs(v)
    if av != 0 and (av < 1e-3 or av >= 1e5):
        return f'{v:.2e}'
    return f'{v:.{digits}f}'


def _fmt_p(p):
    if p is None or not np.isfinite(p):
        return 'n/a'
    return f'{p:.1e}' if p < 1e-3 else f'{p:.3f}'


def _jitter(n, width=0.18, seed=0):
    rng = np.random.default_rng(seed)
    return rng.uniform(-width, width, size=n)


def _not_computed(block, reason, version):
    return [{'block': block, 'quantity': 'all', 'dataset_value': np.nan,
             'benchmark_median': np.nan, 'benchmark_min': np.nan,
             'benchmark_max': np.nan, 'percentile_rank': np.nan,
             'band': 'not computed', 'evidence_class': EVIDENCE_CLASS[block],
             'recommendation': reason, 'reference_version': version}]


def _row(block, quantity, value, ref_values, band, recommendation, version,
         evidence_class=None):
    """One row of the decision summary; evidence_class overrides the class of
    the block for this row."""
    out = {'block': block, 'quantity': quantity,
           'dataset_value': np.nan if value is None else float(value)}
    out.update(_position(out['dataset_value'], ref_values))
    out.update({'band': band,
                'evidence_class': evidence_class or EVIDENCE_CLASS[block],
                'recommendation': recommendation, 'reference_version': version})
    return out


def _assign_band(shift, p, cfg):
    """Supplementary Table 1, block A: negligible when the drift test is not
    significant or the shift is below the lower threshold; moderate up to the
    upper threshold; concerning above it."""
    alpha = float(cfg['alpha'])
    lo = float(cfg['negligible_below_pct'])
    hi = float(cfg['concerning_above_pct'])
    significant = p is not None and np.isfinite(p) and p < alpha
    if shift is None or not np.isfinite(shift):
        return None
    if not significant or shift < lo:
        return 'negligible'
    if shift <= hi:
        return 'moderate'
    return 'concerning'


# ----------------------------------------------------------------------------
# The seven blocks. Each returns (rows, figure, html, status) where status is
# 'computed' or 'not computed: <reason>'.
# ----------------------------------------------------------------------------

def _block_fov_drift(metrics, inputs, ref, version, bands):
    block = BLOCK_NAMES[0]
    cfg = bands['fov_drift']
    info = inputs.get('batch_effect', {'found': False, 'reason': 'no input'})
    if not info['found']:
        return _not_computed(block, info['reason'], version), None, '', \
            f"not computed: {info['reason']}"

    def val(metric):
        sel = _metric_value(metrics, metric, layer=RAW_LAYER)
        return float(sel['value'].iloc[0]) if len(sel) else np.nan

    tau2, lrt_p, dbic = val('tau2_none'), val('lrt_p'), val('delta_bic')
    drift_r, drift_p, slope = val('drift_r'), val('drift_p'), val('drift_slope')
    shift, n_fov = val('bias_shift_pct'), val('n_fov')
    shrinkage = val('shrinkage_factor')
    sel = _metric_value(metrics, 'tau2_none', layer=RAW_LAYER)
    ci = (float(sel['ci_lower'].iloc[0]), float(sel['ci_upper'].iloc[0])) \
        if len(sel) else (np.nan, np.nan)
    band = _assign_band(shift, drift_p, cfg)
    band_cfg = cfg['bands'].get(band or '', {})
    action = band_cfg.get('action', 'no band: the drift statistics are missing')
    rule = band_cfg.get('rule', '')

    quantities = [('tau2_none', tau2, 'tau squared (REML), raw counts'),
                  ('lrt_p', lrt_p, 'LRT p (FOV random intercept)'),
                  ('delta_bic', dbic, 'delta BIC (positive = MELM preferred)'),
                  ('drift_r', drift_r, 'drift Pearson r (u_j on the FOV index)'),
                  ('drift_p', drift_p, 'drift test p'),
                  ('drift_slope', slope, 'drift slope of u_j per FOV'),
                  ('n_fov', n_fov, 'FOVs in the model'),
                  ('bias_shift_pct', shift, 'end-to-end bias shift, percent')]
    rows = []
    for metric, value, _ in quantities:
        rows.append(_row(block, f'{metric}[{RAW_LAYER}]', value,
                         _ref_series(ref, metric, layer=RAW_LAYER),
                         band or 'no band', action, version))

    # ---- figure: one strip per quantity, benchmark slides as grey points,
    #      this dataset as a red diamond
    strips = [('tau2_none', tau2, 'tau squared (raw counts)', 'log'),
              ('delta_bic', dbic, 'delta BIC (raw counts)', 'symlog'),
              ('drift_r', drift_r, 'drift Pearson r', 'linear'),
              ('bias_shift_pct', shift, 'bias shift (%)', 'log')]
    fig, axes = plt.subplots(1, len(strips), figsize=(3.1 * len(strips), 4.2))
    for ax, (metric, value, label, scale) in zip(np.atleast_1d(axes), strips):
        rv = _ref_series(ref, metric, layer=RAW_LAYER)
        if len(rv):
            ax.scatter(_jitter(len(rv)), rv.to_numpy(), s=22, color=BENCHMARK_COLOR,
                       alpha=0.75, linewidths=0, label='benchmark slides',
                       zorder=2)
            med = float(np.median(rv))
            ax.hlines(med, -0.3, 0.3, color=BENCHMARK_COLOR, linewidth=1.2,
                      linestyles='--', label='benchmark median', zorder=3)
        if np.isfinite(value):
            ax.scatter([0], [value], marker='D', s=70, color=DATASET_COLOR,
                       edgecolors='black', linewidths=0.6, zorder=4,
                       label='this dataset')
            ax.annotate(_fmt(value), (0, value), xytext=(6, 0),
                        textcoords='offset points', fontsize=8,
                        color=DATASET_COLOR, va='center')
        if metric == 'bias_shift_pct':
            for thr, name in ((cfg['negligible_below_pct'], 'negligible below'),
                              (cfg['concerning_above_pct'], 'concerning above')):
                ax.axhline(thr, color='#e67e22', linewidth=0.8, linestyle=':')
                ax.text(0.42, thr, f'{name} {thr:g}%', fontsize=7,
                        color='#e67e22', va='bottom', ha='right')
        if scale == 'log':
            vals = np.concatenate([rv.to_numpy() if len(rv) else [],
                                   [value] if np.isfinite(value) else []])
            if len(vals) and np.nanmin(vals) > 0:
                ax.set_yscale('log')
        elif scale == 'symlog':
            ax.set_yscale('symlog', linthresh=10)
        if metric == 'drift_r':
            ax.set_ylim(-1.05, 1.05)
            ax.axhline(0, color='grey', linewidth=0.5)
        ax.set_xlim(-0.5, 0.5)
        ax.set_xticks([])
        ax.set_title(label, fontsize=9)
        ax.grid(axis='y', linewidth=0.3, alpha=0.5)
    handles, labels = np.atleast_1d(axes)[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc='lower center', ncol=3, fontsize=8,
                   frameon=False, bbox_to_anchor=(0.5, -0.04))
    fig.suptitle('FOV drift of this dataset against the benchmark slides',
                 fontsize=11, fontweight='bold')
    plt.tight_layout()

    pos = _position(shift, _ref_series(ref, 'bias_shift_pct', layer=RAW_LAYER))
    pos_text = ''
    if np.isfinite(pos['benchmark_median']):
        pos_text = (f' Across the benchmark slides the bias shift spans '
                    f'{_fmt(pos["benchmark_min"], 1)} to '
                    f'{_fmt(pos["benchmark_max"], 1)} percent (median '
                    f'{_fmt(pos["benchmark_median"], 1)} percent); '
                    f'{_fmt(pos["percentile_rank"], 0)} percent of them lie '
                    f'below this dataset.')
    shrink_text = ''
    if np.isfinite(shrinkage):
        shrink_text = (
            f'<p style="font-size:12px;color:#555">The slope and the shift are '
            f'lower bounds: random intercepts are shrunk towards zero in FOVs '
            f'with few cells (shrinkage factor at the median FOV: '
            f'{_fmt(shrinkage)}; 1 means no shrinkage). The p value of the '
            f'drift test is not affected.</p>\n')
    html = (
        f'<p><b>Band: {band or "no band"}</b> ({rule}). On the raw-counts '
        f'layer the end-to-end bias shift is <b>{_fmt(shift, 1)} percent</b> '
        f'over {_fmt(int(n_fov) if np.isfinite(n_fov) else None)} FOVs '
        f'(slope of the FOV random intercept on the FOV index '
        f'{_fmt(slope, 5)} per FOV, Pearson r = {_fmt(drift_r)}, '
        f'drift test p = {_fmt_p(drift_p)}). The FOV random intercept has '
        f'tau squared = {_fmt(tau2, 5)} (95 percent cluster-bootstrap interval '
        f'{_fmt(ci[0], 5)} to {_fmt(ci[1], 5)}), LRT p = {_fmt_p(lrt_p)}, '
        f'delta BIC = {_fmt(dbic, 1)}.{pos_text}</p>\n'
        f'<p><b>Recommended action (Supplementary Table 1):</b> {action}</p>\n'
        f'{shrink_text}')

    # ---- per-FOV quality-control signals, when the run computed them: one
    #      descriptive table under the band, one row per signal in the summary
    signals_path = info.get('signals_path')
    if signals_path:
        signals = pd.read_csv(signals_path)
        for _, r in signals.iterrows():
            rows.append(_row(block, f"signal_drift_r[{r['signal']}]",
                             r.get('drift_pearson_r'), pd.Series(dtype=float),
                             'no band', 'see block 1', version))
        html += _signal_table_html(signals)
    return rows, fig, html, 'computed'


SIGNAL_LABELS = {'negative': 'negative probes', 'system': 'system probes',
                 'area': 'cell area', 'density': 'cell density',
                 'assignment': 'transcript assignment'}


def _signal_label(signal):
    signal = str(signal)
    if signal.startswith('intensity_'):
        return f"intensity ({signal[len('intensity_'):]})"
    return SIGNAL_LABELS.get(signal, signal)


def _signal_table_html(signals):
    """The per-FOV quality-control signal table of block 1: per signal, its
    column, the response transform, the drift on the FOV index (r, adjusted p,
    slope per FOV) and the correlation of its FOV effect with that of library
    size."""
    def cell(row, column, fmt=_fmt):
        value = row.get(column)
        return fmt(float(value)) if pd.notna(value) else 'n/a'

    body = ''
    for _, r in signals.iterrows():
        body += (
            '<tr>'
            f"<td style='padding:3px 10px'>{_signal_label(r['signal'])}</td>"
            f"<td style='padding:3px 10px'><code>{r.get('column', '')}</code></td>"
            f"<td style='padding:3px 10px'>{r.get('response_transform', '')}</td>"
            f"<td style='padding:3px 10px'>{str(r.get('status', '')).replace('_', ' ')}</td>"
            f"<td style='padding:3px 10px'>{cell(r, 'drift_pearson_r')}</td>"
            f"<td style='padding:3px 10px'>{cell(r, 'drift_p_adjusted', _fmt_p)}</td>"
            f"<td style='padding:3px 10px'>{cell(r, 'drift_slope', lambda v: _fmt(v, 5))}</td>"
            f"<td style='padding:3px 10px'>{cell(r, 'cross_signal_r')}</td>"
            '</tr>\n')
    head = ''.join(f"<th style='text-align:left;padding:3px 10px'>{h}</th>"
                   for h in ('Signal', 'Column', 'Response', 'Status', 'Drift r',
                             'Adjusted p', 'Slope per FOV', 'Cross-signal r'))
    return (
        '<p><b>Per-FOV quality-control signals.</b> Descriptive: no benchmark '
        'band for these signals. Drift r and its Benjamini-Hochberg adjusted p '
        'are those of the signal\'s per-FOV effect on the FOV index; '
        'cross-signal r is the correlation across FOVs of that effect with '
        'the FOV effect of library size.</p>\n'
        "<table style='border-collapse:collapse;font-size:12px;margin:6px 0'>"
        f'<tr>{head}</tr>\n{body}</table>\n')


def _block_residual_fov(metrics, inputs, ref, version, bands):
    """
    Residual FOV effect by normalization, in three groups read from the
    response class of each layer:

      library_size      banded against the raw-counts delta BIC ('reduces' or
                        'does not reduce the FOV effect'). Both criteria count
                        the residual variance, and the comparison is within
                        the dataset.
      pearson_residual  LRT p, delta BIC and the FOV variance share of the
                        per-cell mean residual with its interval, against the
                        benchmark's share for the same layer. Never banded
                        against the raw-counts delta BIC.
      constant_sum      every cell has the same library size, so no model is
                        fitted; banded as CONSTANT_LAYER_LABEL.
    """
    block = BLOCK_NAMES[1]
    info = inputs.get('batch_effect', {'found': False, 'reason': 'no input'})
    cls_rows = _metric_value(metrics, 'response_class').dropna(subset=['value'])
    if not info['found'] or cls_rows.empty:
        reason = info.get('reason') or 'no response class per layer'
        return _not_computed(block, reason, version), None, '', \
            f'not computed: {reason}'

    def per_layer(metric, column='value'):
        sel = _metric_value(metrics, metric)
        return sel.set_index('layer')[column] if len(sel) else pd.Series(dtype=float)

    classes = {l: _code_to_name(v, RESPONSE_CLASS_CODES)
               for l, v in per_layer('response_class').items()}
    statuses = {l: _code_to_name(v, FIT_STATUS_CODES)
                for l, v in per_layer('fit_status').items()}
    dbic, lrt_p = per_layer('delta_bic'), per_layer('lrt_p')
    icc = per_layer('icc_reml')
    icc_lo, icc_hi = per_layer('icc_reml', 'ci_lower'), per_layer('icc_reml', 'ci_upper')

    known = list(classes)
    layers = [l for l in NORM_ORDER if l in known] + \
        [l for l in known if l not in NORM_ORDER]
    fitted = [l for l in layers if statuses.get(l) in FITTED_STATUSES]
    lib = [l for l in fitted if classes[l] == 'library_size']
    resid = [l for l in fitted if classes[l] == 'pearson_residual']
    constant = [l for l in layers if classes[l] == 'constant_sum']
    failed = [l for l in layers if statuses.get(l) == 'failed']
    not_converged = [l for l in fitted if statuses.get(l) == 'fitted_not_converged']
    raw_dbic = float(dbic.get(RAW_LAYER, np.nan)) if RAW_LAYER in lib else np.nan
    caveat = bands.get('constant_sum_caveat', bands.get('library_size_caveat', ''))

    def num(series, layer):
        v = series.get(layer, np.nan)
        return float(v) if v is not None and np.isfinite(v) else np.nan

    rows, reducing, ref_med = [], [], {}
    for layer in lib:
        v = num(dbic, layer)
        rv = _ref_series(ref, 'delta_bic', layer=layer)
        ref_med[layer] = float(np.median(rv)) if len(rv) else np.nan
        if layer == RAW_LAYER:
            band = 'raw counts (reference of the comparison)'
        elif np.isfinite(raw_dbic) and v < raw_dbic:
            band = 'reduces the FOV effect'
            reducing.append(layer)
        else:
            band = 'does not reduce the FOV effect'
        rows.append(_row(block, f'delta_bic[{layer}]', v, rv, band,
                         'compare with the raw-counts layer; delta BIC scales '
                         'with the number of cells, so the benchmark gives the '
                         'order of magnitude, not a threshold', version))
    resid_note = ('modelled on the per-cell mean residual; read the FOV '
                  'variance share (the fraction of that variance, after '
                  'tissue, that lies between FOVs), not a comparison with the '
                  'raw-counts delta BIC')
    resid_band = f'not banded ({RESIDUAL_GROUP_LABEL})'
    for layer in resid:
        rows.append(_row(block, f'icc_reml[{layer}]', num(icc, layer),
                         _ref_series(ref, 'icc_reml', layer=layer),
                         resid_band, resid_note, version))
        rows.append(_row(block, f'lrt_p[{layer}]', num(lrt_p, layer),
                         _ref_series(ref, 'lrt_p', layer=layer),
                         resid_band, resid_note, version))
        rows.append(_row(block, f'delta_bic[{layer}]', num(dbic, layer),
                         _ref_series(ref, 'delta_bic', layer=layer),
                         resid_band, resid_note, version))
    for layer in constant:
        rows.append(_row(block, f'delta_bic[{layer}]', np.nan, [],
                         CONSTANT_LAYER_LABEL, caveat, version))
    for layer in failed:
        rows.append(_row(block, f'delta_bic[{layer}]', np.nan, [],
                         'not fitted',
                         'the batch-effect model failed on this layer; the '
                         'error is in fit_status of the batch-effect summary',
                         version))

    # ---- figure: delta BIC of the library-size layers (top), FOV variance
    #      share of the Pearson-residual layers (bottom); two panels, never
    #      two scales on one axis. The layers with the same library size in
    #      every cell are grey rows below the bars of the top panel.
    panels = [g for g in (lib + constant, resid) if g]
    fig = None
    drew_ref = False
    if panels:
        heights = [0.42 * len(g) + 0.9 for g in panels]
        fig, axes = plt.subplots(len(panels), 1, squeeze=False,
                                 figsize=(8, sum(heights) + 1.3),
                                 gridspec_kw={'height_ratios': heights})
        k = 0
        if lib or constant:
            ax = axes[k, 0]
            k += 1
            y = np.arange(len(lib))
            colors = ['#2c3e50' if l == RAW_LAYER
                      else COLOR_POSITIVE if l in reducing else COLOR_NEGATIVE
                      for l in lib]
            ax.barh(y, [num(dbic, l) for l in lib], color=colors,
                    edgecolor='black', linewidth=0.5, height=0.6, zorder=2)
            grey_y = np.arange(len(lib), len(lib) + len(constant))
            _grey_rows(ax, grey_y)
            for i, layer in enumerate(lib):
                rv = _ref_series(ref, 'delta_bic', layer=layer)
                if len(rv):
                    ax.plot([rv.min(), rv.max()], [i, i], color=BENCHMARK_COLOR,
                            linewidth=1.0, alpha=0.8, zorder=3)
                    ax.scatter([np.median(rv)], [i], marker='|', s=160,
                               color='black', zorder=4)
                    drew_ref = True
            ax.set_yticks(list(y) + list(grey_y))
            ax.set_yticklabels(list(lib) + list(constant), fontsize=8)
            ax.set_ylim(len(lib) + len(constant) - 0.4, -0.6)
            ax.axvline(0, color='black', linewidth=0.8)
            ax.set_xscale('symlog', linthresh=10)
            ax.set_xlabel('delta BIC (positive = FOV random intercept '
                          'preferred; symlog axis)')
            ax.set_title('Layers with a library-size response', fontsize=10,
                         loc='left')
        if resid:
            ax = axes[k, 0]
            y = np.arange(len(resid))
            vals = np.array([num(icc, l) for l in resid])
            ax.barh(y, vals, color=COLOR_RESIDUAL, edgecolor='black',
                    linewidth=0.5, height=0.6)
            drew_interval = False
            for i, layer in enumerate(resid):
                lo, hi = num(icc_lo, layer), num(icc_hi, layer)
                if np.isfinite(lo) and np.isfinite(hi):
                    ax.plot([lo, hi], [i, i], color=INK, linewidth=1.4,
                            zorder=5, solid_capstyle='butt')
                    drew_interval = True
                rv = _ref_series(ref, 'icc_reml', layer=layer)
                if len(rv):
                    ax.plot([rv.min(), rv.max()], [i + 0.38, i + 0.38],
                            color=BENCHMARK_COLOR, linewidth=1.0, alpha=0.8,
                            zorder=3)
                    ax.scatter([np.median(rv)], [i + 0.38], marker='|', s=90,
                               color='black', zorder=4)
                    drew_ref = True
            ax.set_yticks(y)
            ax.set_yticklabels(resid, fontsize=8)
            ax.invert_yaxis()
            upper = np.nanmax(np.concatenate(
                [vals, [num(icc_hi, l) for l in resid], [0.05]]))
            ax.set_xlim(0, min(1.0, 1.25 * upper))
            ax.set_xlabel('FOV variance share of the per-cell mean residual'
                          + (' (dark line: 95 percent bootstrap interval)'
                             if drew_interval else ''))
            ax.set_title(f'Pearson-residual layers ({RESIDUAL_GROUP_LABEL})',
                         fontsize=10, loc='left')
        from matplotlib.patches import Patch
        handles = []
        if lib:
            handles += [Patch(facecolor='#2c3e50', edgecolor='black',
                              label='raw counts'),
                        Patch(facecolor=COLOR_POSITIVE, edgecolor='black',
                              label='lower than raw counts'),
                        Patch(facecolor=COLOR_NEGATIVE, edgecolor='black',
                              label='not lower than raw counts')]
        if constant:
            handles.append(_no_variability_handle())
        if resid:
            handles.append(Patch(facecolor=COLOR_RESIDUAL, edgecolor='black',
                                 label='FOV variance share'))
        if drew_ref:
            from matplotlib.lines import Line2D
            handles.append(Line2D([0], [0], marker='|', color='black',
                                  linestyle='-', markersize=10,
                                  label='benchmark median (line: range)'))
        fig.suptitle('Residual FOV effect by normalization layer', fontsize=11,
                     fontweight='bold')
        fig.legend(handles=handles, fontsize=7, loc='lower center', ncol=3,
                   frameon=False, bbox_to_anchor=(0.5, 0.0))
        plt.tight_layout(rect=(0, 0.07, 1, 0.97))

    def listing(items):
        # 'none' is a layer name, so an empty list must not read as one
        return ', '.join(items) if items else 'no layer'

    html = ''
    if lib:
        others = [l for l in lib if l not in reducing and l != RAW_LAYER]
        html += (
            f'<p><b>Layers with a library-size response.</b> Relative to the '
            f'raw-counts layer (delta BIC {_fmt(raw_dbic, 1)}), the layers that '
            f'lower the FOV contribution to library-size variance on this '
            f'dataset are: <b>{listing(reducing)}</b>. Layers that do not: '
            f'<b>{listing(others)}</b>.</p>\n')
    if resid:
        items = []
        for layer in resid:
            share, lo, hi = num(icc, layer), num(icc_lo, layer), num(icc_hi, layer)
            interval = (f' (95 percent bootstrap interval {_fmt(lo)} to {_fmt(hi)})'
                        if np.isfinite(lo) and np.isfinite(hi) else '')
            rv = _ref_series(ref, 'icc_reml', layer=layer)
            bench = (f'; benchmark share median {_fmt(float(np.median(rv)))} '
                     f'(range {_fmt(float(rv.min()))} to {_fmt(float(rv.max()))})'
                     if len(rv) else '')
            items.append(
                f'<li><b>{layer}</b>: FOV variance share {_fmt(share)}'
                f'{interval}, LRT p = {_fmt_p(num(lrt_p, layer))}, delta BIC = '
                f'{_fmt(num(dbic, layer), 1)}{bench}</li>')
        html += (
            f'<p><b>FOV effect on the Pearson-residual layers '
            f'({RESIDUAL_GROUP_LABEL}).</b> These layers are matrices of signed '
            f'residuals and have no library size. They are modelled on the '
            f'per-cell mean residual, and their FOV effect is read from the FOV '
            f'variance share: the fraction of the variance of that mean, after '
            f'tissue, that lies between FOVs. Their delta BIC is not compared '
            f'with that of the raw counts.</p>\n<ul>\n' + '\n'.join(items)
            + '\n</ul>\n')
    if constant:
        html += f'<p>{no_variability_sentence(constant)} {caveat}</p>\n'
    if failed:
        html += (f'<p><b>Not fitted:</b> {listing(failed)} (the batch-effect '
                 f'model failed; the error is in fit_status of the batch-effect '
                 f'summary).</p>\n')
    if not_converged:
        html += (f'<p><b>Optimizer not converged:</b> {listing(not_converged)}; '
                 f'the statistics of these layers are shown and should be read '
                 f'with care.</p>\n')
    if drew_ref:
        html += ('<p>The black ticks give the benchmark median per layer and the '
                 'grey lines its range. Delta BIC grows with the number of cells, '
                 'so the benchmark positions the order of magnitude of this '
                 'dataset, not a pass or fail threshold.</p>\n')
    return rows, fig, html, 'computed'


def _transformation_family(transformation):
    t = str(transformation)
    if t == 'raw':
        return 'none (identity)'
    if t.startswith('log('):
        return 'log family'
    if t == 'sqrt':
        return 'square root'
    if t == 'acosh':
        return 'acosh'
    if t == 'pearson_residuals':
        return 'Pearson residuals'
    return t


def _block_variance(metrics, inputs, ref, version, bands):
    block = BLOCK_NAMES[2]
    info = inputs.get('transformation', {'found': False, 'reason': 'no input'})
    sel = _metric_value(metrics, 'binned_cv').dropna(subset=['value'])
    if not info['found'] or sel.empty:
        reason = info.get('reason') or 'no binned CV per normalization and transformation'
        return _not_computed(block, reason, version), None, '', \
            f'not computed: {reason}'
    text = bands.get('transformation', {}).get('text', '')
    pivot = sel.pivot_table(index='layer', columns='transformation',
                            values='value', aggfunc='median')
    row_order = [r for r in NORM_ORDER if r in pivot.index] + \
        [r for r in pivot.index if r not in NORM_ORDER]
    col_order = [c for c in TRANSFORM_ORDER if c in pivot.columns] + \
        [c for c in pivot.columns if c not in TRANSFORM_ORDER]
    pivot = pivot.reindex(index=row_order, columns=col_order)

    # benchmark median heatmap on the same grid
    ref_pivot = pd.DataFrame(np.nan, index=row_order, columns=col_order)
    if ref is not None:
        rsel = ref[(ref['metric'] == 'binned_cv')].dropna(subset=['value'])
        if not rsel.empty:
            per_slide = rsel.groupby(['layer', 'transformation', 'dataset'])['value'].median()
            med = per_slide.groupby(['layer', 'transformation']).median()
            for (layer, transformation), v in med.items():
                if layer in ref_pivot.index and transformation in ref_pivot.columns:
                    ref_pivot.loc[layer, transformation] = v

    rows = []
    best_per_norm = {}
    for layer in row_order:
        series = pivot.loc[layer].dropna()
        best = series.idxmin() if len(series) else None
        best_per_norm[layer] = best
        for transformation in col_order:
            v = pivot.loc[layer, transformation]
            if not np.isfinite(v):
                continue
            rv = _ref_series(ref, 'binned_cv', layer=layer,
                             transformation=transformation)
            band = 'lowest binned CV for this normalization' if transformation == best else ''
            rows.append(_row(block, f'binned_cv[{layer},{transformation}]',
                             float(v), rv, band, text, version))

    # the family that stabilizes this dataset: lowest median binned CV across
    # the normalizations where it was evaluated
    fam = {}
    for transformation in col_order:
        col = pivot[transformation].dropna()
        if len(col):
            fam.setdefault(_transformation_family(transformation), []).extend(col.tolist())
    fam_med = {k: float(np.median(v)) for k, v in fam.items()}
    best_fam = min(fam_med, key=fam_med.get) if fam_med else None
    overall = sel.loc[sel['value'].idxmin()]

    # ---- figure: dataset heatmap next to the benchmark heatmap
    both = np.concatenate([pivot.to_numpy().ravel(), ref_pivot.to_numpy().ravel()])
    both = both[np.isfinite(both)]
    vmin, vmax = (float(both.min()), float(both.max())) if both.size else (0, 1)
    fig, axes = plt.subplots(1, 2, figsize=(max(10, 1.0 * len(col_order) * 2),
                                            max(4, 0.45 * len(row_order))))
    for ax, mat, title in ((axes[0], pivot, 'this dataset'),
                           (axes[1], ref_pivot, 'benchmark slides (median)')):
        im = ax.imshow(mat.to_numpy(dtype=float), aspect='auto', cmap='RdYlGn_r',
                       vmin=vmin, vmax=vmax)
        ax.set_xticks(range(len(col_order)))
        ax.set_xticklabels(col_order, rotation=45, ha='right', fontsize=7)
        ax.set_yticks(range(len(row_order)))
        ax.set_yticklabels(row_order, fontsize=7)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                v = mat.to_numpy()[i, j]
                if np.isfinite(v):
                    ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=6)
        ax.set_title(f'Binned CV of variance: {title}', fontsize=10)
    fig.colorbar(im, ax=axes, shrink=0.8, label='binned CV (lower = more stable)')

    html = (
        f'<p>The binned CV of a combination uses only the genes with a positive '
        f'mean and a positive variance under it; under log(x+c) with c below 1 '
        f'and for SpaNorm-pearson these are often a small minority of the genes, '
        f'so those values are not comparable with the others. '
        f'The lowest binned coefficient of variation on this dataset is '
        f'<b>{_fmt(float(overall["value"]))}</b> for <b>{overall["layer"]}</b> '
        f'with <b>{overall["transformation"]}</b>. Across the normalizations '
        f'where each family was evaluated, the family with the lowest median '
        f'binned CV is <b>{best_fam}</b> '
        f'({", ".join(f"{k}: {_fmt(v)}" for k, v in sorted(fam_med.items(), key=lambda kv: kv[1]))}). '
        f'Per normalization, the lowest value is reached with: '
        f'{"; ".join(f"{k}: {v}" for k, v in best_per_norm.items() if v)}.</p>\n'
        f'<p><b>Supplementary Table 1:</b> {text}</p>\n')
    return rows, fig, html, 'computed'


def _block_goals(metrics, inputs, ref, version, bands):
    block = BLOCK_NAMES[3]
    goals = bands['normalization_by_goal']
    rows, panels, texts, missing = [], [], [], []
    # not every benchmark slide has every metric (the HVG benchmark leaves
    # marker AUROC empty on some slides), so each goal states how many slides
    # its benchmark values come from
    n_ref_total = int(ref['dataset'].nunique()) if ref is not None else 0
    for key, g in goals.items():
        metric = g['metric']
        higher = bool(g.get('higher_is_better', True))
        group = 'pathway' if metric == 'pathway_neutrality' else 'hvg_benchmark'
        info = inputs.get(group, {'found': False, 'reason': 'no input'})
        sel = _metric_value(metrics, metric).dropna(subset=['value'])
        if not info['found'] or sel.empty:
            reason = info.get('reason') or f'no {metric} values'
            missing.append((g['label'], reason))
            rows += [dict(r, quantity=f'{metric}[all]') for r in
                     _not_computed(block, f'{g["label"]}: {reason}', version)]
            continue
        # one value per method: median over the HVG fractions the run used
        per_method = sel.groupby('layer')['value'].median()
        fracs = sorted(set(sel['hvg_fraction'].dropna().astype(float)))
        ref_per_method = {}
        for layer in per_method.index:
            rv = _ref_series(ref, metric, layer=layer,
                             hvg_fraction=fracs if fracs else None)
            ref_per_method[layer] = rv
        ref_med = pd.Series({l: (float(np.median(v)) if len(v) else np.nan)
                             for l, v in ref_per_method.items()})
        n_ref_goal = len(_ref_series(ref, metric,
                                     hvg_fraction=fracs if fracs else None))
        coverage = (f'{g["metric_label"]} on {n_ref_goal} of {n_ref_total} '
                    f'benchmark slides')
        order = per_method.sort_values(ascending=not higher, kind='mergesort')
        # tied methods (the three library-size layers select the same genes)
        # share a rank
        ranks = order.rank(method='min', ascending=not higher).astype(int).to_dict()
        ref_order = ref_med.dropna().sort_values(ascending=not higher, kind='mergesort')
        ref_ranks = ref_order.rank(method='min', ascending=not higher).astype(int).to_dict()
        for layer, v in order.items():
            band = f'rank {ranks[layer]} of {len(order)}'
            if layer in ref_ranks:
                band += (f' (benchmark rank {ref_ranks[layer]} of '
                         f'{len(ref_ranks)}; benchmark values from '
                         f'{len(ref_per_method[layer])} of {n_ref_total} slides)')
            rows.append(_row(block, f'{metric}[{layer}]', float(v),
                             ref_per_method[layer], band,
                             f'{g["label"]}: {g["text"]}', version))
        top = ', '.join(l for l in order.index if ranks[l] == 1)
        ref_top = ', '.join(l for l in ref_order.index if ref_ranks[l] == 1) \
            if len(ref_order) else None
        texts.append(
            f'<li><b>{g["label"]}</b> ({g["metric_label"]}, '
            f'{"higher" if higher else "lower"} is better): on this dataset '
            f'<b>{top}</b> {"rank" if "," in top else "ranks"} first '
            f'({_fmt(float(order.iloc[0]))}), '
            + (f'the benchmark {"ranks" if "," not in ref_top else "puts"} <b>{ref_top}</b> first '
               f'(median {_fmt(float(ref_order.iloc[0]))}; {coverage}); ' if ref_top
               else (f'no benchmark slide has {g["metric_label"]} at these '
                     f'fractions; ' if ref is not None else ''))
            + f'Supplementary Table 1 recommends <b>{g["recommended_label"]}</b>. '
            f'{g["text"]}</li>')
        panels.append((g['label'], g['metric_label'], higher, order, ref_med, ranks))

    if not panels:
        reason = '; '.join(f'{lbl}: {rsn}' for lbl, rsn in missing)
        return rows, None, '', f'not computed: {reason}'

    # ---- figure: one ranked dot plot per goal
    fig, axes = plt.subplots(1, len(panels), figsize=(4.6 * len(panels), 4.8))
    for ax, (label, metric_label, higher, order, ref_med, ranks) in zip(np.atleast_1d(axes), panels):
        y = np.arange(len(order))
        ax.scatter(order.to_numpy(), y, s=55, color=DATASET_COLOR,
                   edgecolors='black', linewidths=0.5, zorder=4,
                   label='this dataset (median over HVG fractions)')
        rvals = ref_med.reindex(order.index).to_numpy(dtype=float)
        if np.isfinite(rvals).any():
            ax.scatter(rvals, y, s=55, facecolors='none',
                       edgecolors=BENCHMARK_COLOR, linewidths=1.2, zorder=3,
                       label='benchmark median')
        ax.set_yticks(y)
        ax.set_yticklabels([f'{ranks[l]}. {l}' for l in order.index], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel(f'{metric_label} ({"higher" if higher else "lower"} is better)',
                      fontsize=8)
        ax.set_title(label, fontsize=10, fontweight='bold')
        ax.grid(axis='x', linewidth=0.3, alpha=0.5)
    handles, labels = np.atleast_1d(axes)[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=2, fontsize=8,
               frameon=False, bbox_to_anchor=(0.5, -0.03))
    plt.tight_layout()

    html = '<ul>\n' + '\n'.join(texts) + '\n</ul>\n'
    if missing:
        html += ('<p style="color:#b26a00">Not computed: '
                 + '; '.join(f'{lbl} ({rsn})' for lbl, rsn in missing)
                 + '.</p>\n')
    caveat = bands.get('cross_method_caveat', {}).get('text', '')
    if caveat:
        html += f'<p><b>Cross-method comparison (Supplementary Table 1):</b> {caveat}</p>\n'
    status = 'computed' if not missing else \
        'computed in part: ' + '; '.join(f'{lbl} not computed ({rsn})' for lbl, rsn in missing)
    return rows, fig, html, status


def _block_hvg(metrics, inputs, ref, version, bands):
    block = BLOCK_NAMES[4]
    cfg = bands['hvg_selection']
    info = inputs.get('hvg_benchmark', {'found': False, 'reason': 'no input'})
    sel = _metric_value(metrics, 'delta_ari_hvg_random').dropna(subset=['value'])
    if not info['found'] or sel.empty:
        reason = info.get('reason') or \
            'no HVG against random comparison (needs hvg_stability and random_stability_mean below 100 percent HVG)'
        return _not_computed(block, reason, version), None, '', \
            f'not computed: {reason}'
    fracs = sorted(set(sel['hvg_fraction'].astype(float)))
    per_frac = sel.groupby('hvg_fraction')['value'].median()
    n_layers = sel.groupby('hvg_fraction')['layer'].nunique()

    # share of layers whose HVG stability exceeds every random draw: read the
    # random values back from the checkpoints
    above = {}
    hvg_files = sorted(glob(os.path.join(info['path'], '*.csv'))) if info.get('path') else []
    if hvg_files:
        frames = []
        for f in hvg_files:
            try:
                frames.append(pd.read_csv(f))
            except Exception:
                continue
        if frames:
            hv = pd.concat(frames, ignore_index=True)
            if {'hvg_stability', 'random_stability_values', 'hvg_fraction'}.issubset(hv.columns):
                for _, r in hv.iterrows():
                    frac = float(r['hvg_fraction'])
                    if frac >= 1.0 or pd.isna(r['hvg_stability']):
                        continue
                    try:
                        rand = json.loads(r['random_stability_values']) \
                            if isinstance(r['random_stability_values'], str) else []
                    except Exception:
                        rand = []
                    if not rand:
                        continue
                    k, n = above.get(frac, (0, 0))
                    above[frac] = (k + int(float(r['hvg_stability']) > max(rand)), n + 1)

    rows = []
    lo, hi = cfg['advised_fraction_range']
    for frac in fracs:
        v = float(per_frac[frac])
        rv = _ref_series(ref, 'delta_ari_hvg_random', hvg_fraction=frac)
        k, n = above.get(frac, (None, None))
        band = f'HVG above the random null in {k} of {n} layers' if n else ''
        rows.append(_row(block, f'delta_ari_hvg_random[fraction={frac:g}]', v,
                         rv, band, cfg['text'], version))

    # ---- figure: dataset line against the benchmark band
    fig, ax = plt.subplots(figsize=(7, 4.2))
    x = np.array(fracs) * 100
    if ref is not None:
        band_lo, band_hi, band_med = [], [], []
        for frac in fracs:
            rv = _ref_series(ref, 'delta_ari_hvg_random', hvg_fraction=frac)
            band_lo.append(rv.min() if len(rv) else np.nan)
            band_hi.append(rv.max() if len(rv) else np.nan)
            band_med.append(float(np.median(rv)) if len(rv) else np.nan)
        if np.isfinite(band_lo).any():
            ax.fill_between(x, band_lo, band_hi, color=BENCHMARK_COLOR, alpha=0.2,
                            label='benchmark slides (range of per-slide medians)')
            ax.plot(x, band_med, color=BENCHMARK_COLOR, linewidth=1.3,
                    linestyle='--', label='benchmark median')
    for layer, sub in sel.groupby('layer'):
        sub = sub.sort_values('hvg_fraction')
        ax.scatter(sub['hvg_fraction'] * 100, sub['value'], s=12, color=DATASET_COLOR,
                   alpha=0.35, linewidths=0)
    ax.plot(x, [per_frac[f] for f in fracs], 'o-', color=DATASET_COLOR,
            linewidth=1.8, markersize=6, markeredgecolor='black',
            label='this dataset (median over layers; dots: layers)')
    ax.axhline(0, color='black', linewidth=0.7)
    ax.axvspan(lo * 100, hi * 100, color='#27ae60', alpha=0.08,
               label=f'advised range {lo:.0%} to {hi:.0%} (Supplementary Table 1)')
    ax.set_xticks(x)
    ax.set_xticklabels([f'{f:.0%}' for f in fracs])
    ax.set_xlabel('HVG fraction')
    ax.set_ylabel('delta ARI: HVG set minus random gene sets')
    ax.set_title('Gain of HVG selection over random gene sets', fontsize=11,
                 fontweight='bold')
    ax.legend(fontsize=7, frameon=False, loc='best')
    ax.grid(linewidth=0.3, alpha=0.5)
    plt.tight_layout()

    parts = []
    for frac in fracs:
        k, n = above.get(frac, (None, None))
        parts.append(f'{frac:.0%}: median delta ARI {_fmt(float(per_frac[frac]))}'
                     + (f', HVG above the random null in {k} of {n} layers' if n else ''))
    helps = [frac for frac in fracs if above.get(frac, (0, 0))[1]
             and above[frac][0] > above[frac][1] / 2]
    verdict = ('HVG selection exceeds the random null for most layers at '
               + ', '.join(f'{f:.0%}' for f in helps)) if helps else \
        'HVG selection does not exceed the random null for most layers at any fraction'
    html = (f'<p>{verdict} on this dataset ({"; ".join(parts)}). The delta ARI '
            f'measures clustering stability, not correctness.</p>\n'
            f'<p><b>Supplementary Table 1:</b> {cfg["text"]}</p>\n')
    return rows, fig, html, 'computed'


def _block_caveat(metrics, inputs, ref, version, bands):
    block = BLOCK_NAMES[5]
    fixed = bands['caveat']['text']
    info = inputs.get('annotation_agreement', {'found': False, 'reason': 'no input'})
    sel = _metric_value(metrics, 'mean_ari_vs_others').dropna(subset=['value'])
    if not info['found'] or sel.empty:
        reason = info.get('reason') or 'no annotation agreement matrix'
        rows = _not_computed(block, reason, version)
        html = f'<p><b>{fixed}</b></p>\n'
        return rows, None, html, f'not computed: {reason} (the caveat holds regardless)'
    per = sel.set_index('layer')['value']
    layers = [l for l in NORM_ORDER if l in per.index] + \
        [l for l in per.index if l not in NORM_ORDER]
    divergent_thr = float(bands['caveat'].get('divergent_below_ari', 0.5))
    rows = []
    for layer in layers:
        v = float(per[layer])
        rv = _ref_series(ref, 'mean_ari_vs_others', layer=layer)
        band = 'divergent' if v < divergent_thr else 'consistent'
        rows.append(_row(block, f'mean_ari_vs_others[{layer}]', v, rv, band,
                         fixed, version))
    focus = bands['caveat'].get('highlight_layer', 'spanorm.pearson')
    focus_v = float(per.get(focus, np.nan))
    # the other methods among themselves: the matrix without the focus layer's
    # row and column, so that no pair with the focus layer enters the value it
    # is contrasted with
    among = np.nan
    if info.get('path'):
        ari = _read_ari_matrix(info['path'])
        sub = ari.drop(index=focus, errors='ignore').drop(columns=focus,
                                                          errors='ignore')
        vals = [_mean_ari_against_others(sub, l) for l in sub.index]
        vals = [v for v in vals if np.isfinite(v)]
        if vals:
            among = float(np.mean(vals))

    # ---- figure: mean ARI against the other methods, per method
    fig, ax = plt.subplots(figsize=(7, max(3.2, 0.38 * len(layers))))
    y = np.arange(len(layers))
    ax.barh(y, [float(per[l]) for l in layers],
            color=[('#8e44ad' if l == focus else DATASET_COLOR) for l in layers],
            edgecolor='black', linewidth=0.5, label='this dataset')
    drew = False
    for i, layer in enumerate(layers):
        rv = _ref_series(ref, 'mean_ari_vs_others', layer=layer)
        if len(rv):
            ax.scatter([np.median(rv)], [i], marker='|', s=160, color='black',
                       zorder=4, label='benchmark median' if not drew else None)
            drew = True
    ax.set_yticks(y)
    ax.set_yticklabels(layers, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.axvline(divergent_thr, color='#e67e22', linewidth=0.8, linestyle=':')
    ax.set_xlabel('mean pairwise ARI against the other normalization methods')
    ax.set_title('Annotation agreement: how far each method sits from the consensus',
                 fontsize=11, fontweight='bold')
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, fontsize=7, loc='lower center', ncol=2,
               frameon=False, bbox_to_anchor=(0.5, -0.02))
    plt.tight_layout(rect=(0, 0.06, 1, 1))

    html = (
        f'<p>On this dataset <b>{focus}</b> agrees with the other methods at a '
        f'mean ARI of <b>{_fmt(focus_v)}</b>, against {_fmt(among)} for the '
        f'other methods among themselves (the matrix is in section 4 below). '
        f'{bands.get("cross_method_caveat", {}).get("text", "")}</p>\n'
        f'<p><b>{fixed}</b></p>\n')
    return rows, fig, html, 'computed'


# Rows of block 7 at the default setting: metric, what the row measures,
# whether lower values rank first (None: not ranked), label in the report.
NICHE_ROWS = [
    ('niche_chaos', 'internal', True, 'spatial continuity (CHAOS)'),
    ('niche_mean_ari_vs_others', 'internal', False, 'mean ARI against the other normalizations'),
    ('niche_nmi_fov_region', 'internal', True, 'NMI between niche and FOV within regions'),
    ('niche_nmi_region', 'external', False, 'NMI between niche and region'),
    ('niche_max_enrichment', 'external', False, 'mean largest log2 enrichment per region'),
    ('n_niches', 'internal', None, 'number of niches'),
]


def _niche_ref_series(ref, metric, layer):
    """One value per benchmark slide of a niche metric for a layer; the
    reference may write the layer with a hyphen or a dot."""
    if ref is None:
        return pd.Series(dtype=float)
    sel = ref[(ref['metric'] == metric)
              & (ref['layer'].map(lambda v: canonical_layer(v) if v else v) == layer)]
    sel = sel.dropna(subset=['value'])
    if sel.empty:
        return pd.Series(dtype=float)
    return sel.groupby('dataset')['value'].median()


def _block_niches(metrics, inputs, ref, version, bands):
    """
    Spatial niches (BANKSY) per normalization at one setting of the grid, the
    default setting of decision_bands.json when the run computed it. The
    enrichment rows (NMI with the region labels, mean largest enrichment) are
    labelled external; the continuity, agreement, FOV and count rows internal.
    The layers are ranked by each diagnostic; there is no action band.
    """
    block = BLOCK_NAMES[6]
    cfg = bands['spatial_niches']
    info = inputs.get('niche', {'found': False, 'reason': 'no input'})
    if not info['found']:
        reason = info.get('reason') or 'no niche summary'
        rows = _not_computed(
            block, f'{reason}; the enrichment rows would be external where '
                   f'region annotations are supplied', version)
        return rows, None, '', f'not computed: {reason}'

    settings = info.get('settings') or []
    default = (float(cfg['default_setting']['lambda']),
               float(cfg['default_setting']['resolution']))
    setting = default if default in settings else settings[-1]
    tag = f'[l{setting[0]},r{setting[1]}]'
    setting_text = f'lambda {setting[0]:g}, resolution {setting[1]:g}'

    rows, panels, texts = [], [], []
    for metric, evidence, ascending, label in NICHE_ROWS:
        sel = metrics[metrics['metric'] == metric + tag].dropna(subset=['value'])
        if sel.empty:
            continue
        values = sel.groupby('layer')['value'].first()
        text = cfg['rows'][metric]
        if ascending is None:
            order = values.sort_index()
            ranks = {}
        else:
            order = values.sort_values(ascending=ascending, kind='mergesort')
            ranks = order.rank(method='min', ascending=ascending).astype(int).to_dict()
        ref_values = {layer: _niche_ref_series(ref, metric + tag, layer)
                      for layer in order.index}
        for layer, value in order.items():
            band = f'rank {ranks[layer]} of {len(order)}' if ranks else 'no band'
            rows.append(_row(block, f'{metric}[{layer}]', float(value),
                             ref_values[layer], band, f'{text} ({setting_text})',
                             version, evidence_class=evidence))
        if ranks:
            first = ', '.join(l for l in order.index if ranks[l] == 1)
            texts.append(
                f'<li><b>{label}</b> [{evidence}] '
                f'({"lower" if ascending else "higher"} ranks first): <b>{first}</b> '
                f'({_fmt(float(order.iloc[0]))}); range {_fmt(float(values.min()))} '
                f'to {_fmt(float(values.max()))} over {len(order)} normalizations.</li>')
            ref_med = pd.Series({l: (float(np.median(v)) if len(v) else np.nan)
                                 for l, v in ref_values.items()})
            panels.append((label, ascending, order, ref_med, ranks))
        else:
            texts.append(
                f'<li><b>{label}</b> [{evidence}]: {int(values.min())} to '
                f'{int(values.max())} over {len(order)} normalizations.</li>')
    if not rows:
        reason = f'the niche summaries hold no value at {setting_text}'
        return _not_computed(block, reason, version), None, '', f'not computed: {reason}'

    # ---- figure: one ranked dot plot per diagnostic, and the number of
    #      niches of every layer across the settings of the grid
    counts = metrics[metrics['metric'].str.startswith('n_niches[')].dropna(subset=['value'])
    fig, axes = plt.subplots(1, len(panels) + 1,
                             figsize=(4.0 * (len(panels) + 1), 4.8))
    axes = np.atleast_1d(axes)
    for ax, (label, ascending, order, ref_med, ranks) in zip(axes, panels):
        y = np.arange(len(order))
        ax.scatter(order.to_numpy(), y, s=55, color=DATASET_COLOR,
                   edgecolors='black', linewidths=0.5, zorder=4,
                   label='this dataset')
        rvals = ref_med.reindex(order.index).to_numpy(dtype=float)
        if np.isfinite(rvals).any():
            ax.scatter(rvals, y, s=55, facecolors='none',
                       edgecolors=BENCHMARK_COLOR, linewidths=1.2, zorder=3,
                       label='benchmark median')
        ax.set_yticks(y)
        ax.set_yticklabels([f'{ranks[l]}. {l}' for l in order.index], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel(f'{"lower" if ascending else "higher"} ranks first', fontsize=8)
        ax.set_title(label, fontsize=9, fontweight='bold')
        ax.locator_params(axis='x', nbins=4)
        ax.tick_params(axis='x', labelsize=8)
        ax.grid(axis='x', linewidth=0.3, alpha=0.5)
    ax = axes[-1]
    tags = [f'[l{lam},r{res}]' for lam, res in settings]
    for layer, group in counts.groupby('layer'):
        by_tag = group.set_index(group['metric'].str[len('n_niches'):])['value']
        ax.plot(range(len(tags)), by_tag.reindex(tags).to_numpy(dtype=float),
                marker='o', markersize=3, linewidth=0.9, label=layer)
    ax.set_xticks(range(len(tags)))
    ax.set_xticklabels([f'{lam:g} / {res:g}' for lam, res in settings],
                       rotation=60, ha='right', fontsize=7)
    ax.set_xlabel('lambda / resolution', fontsize=8)
    ax.set_title('number of niches across the grid', fontsize=9, fontweight='bold')
    ax.grid(axis='y', linewidth=0.3, alpha=0.5)
    ax.legend(fontsize=6, frameon=False, ncol=2)
    handles, labels = axes[0].get_legend_handles_labels()
    if panels and handles:
        fig.legend(handles, labels, loc='lower center', ncol=2, fontsize=8,
                   frameon=False, bbox_to_anchor=(0.4, -0.03))
    plt.tight_layout()

    html = (f'<p>Niches at {setting_text}, of the {len(settings)} settings the '
            f'run computed.</p>\n<ul>\n' + '\n'.join(texts) + '\n</ul>\n'
            f'<p>{cfg["text"]}</p>\n'
            '<p style="font-size:12px;color:#555">The enrichment rows measure '
            'agreement with the region annotations supplied with the dataset '
            '(<code>external</code>); the continuity, the agreement between '
            'normalizations, the FOV rows and the number of niches measure '
            'internal consistency (<code>internal</code>).</p>\n')
    if info.get('regions_note'):
        html += (f'<p style="color:#b26a00">Enrichment rows not computed: '
                 f'{info["regions_note"]}.</p>\n')
    return rows, fig, html, 'computed'


def build_decision_summary(results_dir, reference_path=None, bands=None,
                           pathway_dir=None, dataset_name=None, skipped=None,
                           fov_signals=None, hvg_threshold=None):
    """
    Compute the seven blocks of the decision summary for one run.

    Parameters
    ----------
    results_dir : str
        The run's evaluation tree (output_folder_path/evaluation).
    reference_path : str or None
        The benchmark reference table. None or '' selects the newest table
        shipped under reference/; a path that does not exist is reported and
        the blocks are computed without benchmark positioning.
    bands : dict or None
        The Supplementary Table 1 constants; None loads decision_bands.json.
    pathway_dir : str or None
        Where the pathway tables are (default: beside the evaluation tree).
    dataset_name : str or None
        Name used for the dataset when the run files do not carry one.
    skipped : dict or None
        Input groups the run skipped by configuration, mapped to the reason
        (see collect_run_metrics); their blocks are reported as not computed
        with that reason and their files are not read.
    fov_signals : bool or None
        False when the run did not compute the per-FOV signal diagnostic:
        block 1 then shows no signal table.
    hvg_threshold : float or None
        The configured HVG threshold, recorded as the HVG fraction of the
        niche metrics.

    Returns
    -------
    dict with 'table' (DataFrame with SUMMARY_COLUMNS), 'blocks' (list of
    dicts with name, status, figure, html), 'reference_version', 'metrics',
    'inputs' and 'notes'.
    """
    bands = bands or load_bands()
    notes = []
    z_flag = float(bands.get('pathway_neutrality', {}).get('z_flag', 1.5))
    metrics, inputs = collect_run_metrics(results_dir, pathway_dir=pathway_dir,
                                          dataset_name=dataset_name,
                                          z_flag=z_flag, skipped=skipped,
                                          fov_signals=fov_signals,
                                          hvg_threshold=hvg_threshold)
    if skipped:
        notes.append('not computed because this run skipped them: '
                     + '; '.join(f'{STAGE_LABELS.get(k, k)} ({v})'
                                 for k, v in skipped.items()))
    if not reference_path:
        reference_path = find_default_reference()
        if reference_path is None:
            notes.append('no benchmark reference table is shipped under '
                         f'{REFERENCE_DIR}; blocks are computed without '
                         'benchmark positioning')
    elif not os.path.exists(reference_path):
        notes.append(f'the reference table {reference_path} does not exist; '
                     'blocks are computed without benchmark positioning')
    ref, version = load_reference(reference_path)
    if ref is not None:
        dataset = metrics['dataset'].iloc[0] if len(metrics) else dataset_name
        if dataset is not None and (ref['dataset'] == dataset).any():
            ref = ref[ref['dataset'] != dataset]
            notes.append(f'{dataset} is itself a benchmark slide; it was '
                         'excluded from its own reference values')

    blocks = []
    table_rows = []
    for name, fn in ((BLOCK_NAMES[0], _block_fov_drift),
                     (BLOCK_NAMES[1], _block_residual_fov),
                     (BLOCK_NAMES[2], _block_variance),
                     (BLOCK_NAMES[3], _block_goals),
                     (BLOCK_NAMES[4], _block_hvg),
                     (BLOCK_NAMES[5], _block_caveat),
                     (BLOCK_NAMES[6], _block_niches)):
        try:
            rows, fig, html, status = fn(metrics, inputs, ref, version, bands)
        except Exception as exc:
            reason = f'failed: {type(exc).__name__}: {exc}'
            rows, fig, html, status = _not_computed(name, reason, version), None, '', \
                f'not computed ({reason})'
        table_rows.extend(rows)
        blocks.append({'name': name, 'status': status, 'figure': fig,
                       'html': html})
    table = pd.DataFrame(table_rows, columns=SUMMARY_COLUMNS)
    return {'table': table, 'blocks': blocks, 'reference_version': version,
            'metrics': metrics, 'inputs': inputs, 'notes': notes,
            'reference_path': reference_path}


def render_decision_summary(summary, csv_path, bands):
    """HTML of the decision summary section, with its figures inlined. Each
    block shows its evidence class (BLOCK_CLASS_LABEL, else EVIDENCE_CLASS) in
    the status table and in its heading. The fixed caveat sentence is part of
    block 6, computed or not."""
    def class_label(name):
        return BLOCK_CLASS_LABEL.get(name, EVIDENCE_CLASS[name])

    status_rows = ''.join(
        f"<tr><td style='padding:4px 12px'>{b['name']}</td>"
        f"<td style='padding:4px 12px'>"
        + (f"<span style='color:#1a7f37;font-weight:600'>{b['status']}</span>"
           if b['status'] == 'computed' else
           f"<span style='color:#b26a00;font-weight:600'>{b['status']}</span>")
        + f"</td><td style='padding:4px 12px'>{class_label(b['name'])}</td></tr>"
        for b in summary['blocks'])
    html = (
        '<h2>Decision summary</h2>\n'
        '<p style="font-size:13px;color:#444">The output of the decision layer: '
        'the recommendation bands of Supplementary Table 1 of the BISTRO '
        'manuscript applied to the diagnostics of this dataset, each positioned '
        'against the same quantity on the benchmark slides (grey). The '
        'percentile rank in the table is the share of benchmark slides whose '
        'value lies below this dataset. Each block states what its diagnostics '
        'measure: <code>statistical</code>, a property of the data '
        'representation itself, before any clustering or annotation (blocks 1 '
        'to 3); <code>internal</code>, the internal consistency of a pipeline '
        'or the agreement between pipelines, measured without any independent '
        'observation of the tissue (blocks 4 to 6 and the continuity, '
        'agreement and FOV rows of block 7); or <code>external</code>, '
        'agreement with an independent observation of the same tissue supplied '
        'by the user (the enrichment of the spatial niches within region '
        'annotations, block 7, where such annotations were supplied and are '
        'not themselves computational). Only the external rows bear on '
        'biological correctness, to the extent of the reference supplied; no '
        'other block computes external validity. '
        f'Benchmark reference: <code>{summary["reference_version"]}</code>. '
        f'Table: <code>{os.path.basename(csv_path)}</code> beside this report. '
        'Abbreviations: FOV (field of view), HVG (highly variable genes), LRT '
        '(likelihood-ratio test), BIC (Bayesian information criterion), REML '
        '(restricted maximum likelihood), ARI (adjusted Rand index), AUROC (area '
        'under the receiver operating characteristic curve), CV (coefficient of '
        'variation), PC1 (first principal component), iST (imaging-based '
        'spatial transcriptomics), CPM, CP10K and CP100 (counts per million, '
        'per ten thousand and per hundred: each cell\'s counts scaled to that '
        'total).</p>\n')
    if summary['notes']:
        html += ('<p style="font-size:12px;color:#b26a00">'
                 + ' '.join(n + '.' for n in summary['notes']) + '</p>\n')
    html += ("<table style='border-collapse:collapse;font-size:13px;margin:8px 0'>"
             "<tr><th style='text-align:left;padding:4px 12px'>Block</th>"
             "<th style='text-align:left;padding:4px 12px'>Status</th>"
             "<th style='text-align:left;padding:4px 12px'>Evidence</th></tr>"
             f"{status_rows}</table>\n")
    for b in summary['blocks']:
        html += (f'<h3>{b["name"]} <span style="font-weight:400;color:#666">'
                 f'[{class_label(b["name"])}]</span></h3>\n')
        if b['status'] != 'computed':
            html += (f'<p style="color:#b26a00"><b>{b["status"]}.</b></p>\n')
        if b['figure'] is not None:
            b64 = fig_to_base64(b['figure'])
            html += f'<img src="data:image/png;base64,{b64}" />\n'
        html += b['html']
    return html


# ============================================================================
# HTML generation
# ============================================================================

def generate_html_report(results_dir, dataset_name, output_html,
                         reference_path=None, pathway_dir=None,
                         bands_path=None, config=None):
    """
    config : dict or None
        What run_BISTRO.nf resolved for the run: skip_hvg_bench,
        skip_annotation, skip_pathway, skip_batch_effect and skip_niche (True,
        False or None when not passed), fov_signals (whether the per-FOV
        signal diagnostic ran), hvg_threshold and the lists normalizations,
        hvg_fractions and annotation_fractions (lists or None). None: infer
        the stages from the files found.
    """
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    sections = []
    summary_css = ''
    out_dir = os.path.dirname(os.path.abspath(output_html))
    os.makedirs(out_dir, exist_ok=True)

    # ==== Stages of this run: what was computed, what was skipped. The
    #      sections and the decision blocks of a skipped stage are marked as
    #      not computed and its files are not read; the result is written to
    #      stages_computed.json beside the report at the end.
    config = dict(config or {})
    flags_given = any(config.get(k) is not None
                      for k in ('skip_hvg_bench', 'skip_annotation', 'skip_pathway',
                                'skip_batch_effect', 'skip_niche'))
    stages = resolve_stages(results_dir, config, pathway_dir=pathway_dir or None)
    skipped = {k: v['reason'] for k, v in stages.items() if v['skipped']}
    section_status = {}
    decision_status = {}
    for key, stage in stages.items():
        print(f"Stage {key}: {'computed' if stage['computed'] else 'not computed'}"
              + (f" ({stage['reason']})" if stage['reason'] else ''))

    # ==== Decision summary: opens the report, written to decision_summary.csv
    #      beside it. Any failure here degrades to a message in the report;
    #      the diagnostic sections below are generated regardless.
    decision_csv = os.path.join(out_dir, 'decision_summary.csv')
    try:
        bands = load_bands(bands_path or None)
        summary = build_decision_summary(
            results_dir, reference_path=reference_path or None, bands=bands,
            pathway_dir=pathway_dir or None, dataset_name=dataset_name,
            skipped=skipped, fov_signals=config.get('fov_signals'),
            hvg_threshold=config.get('hvg_threshold'))
        sections.append(render_decision_summary(summary, decision_csv, bands))
        summary['table'].to_csv(decision_csv, index=False)
        print(f"Decision summary saved: {decision_csv}")
        for block in summary['blocks']:
            print(f"  {block['name']}: {block['status']}")
            decision_status[block['name']] = block['status']
    except Exception as exc:
        sections.append(
            f'<h2>Decision summary</h2>\n'
            f'<p style="color:#b42318">The decision summary could not be '
            f'generated: {type(exc).__name__}: {exc}</p>\n')
        decision_status = {'error': f'{type(exc).__name__}: {exc}'}

    # ==== Section 0: Cell Overview ====
    # The cell overview and every table of section 1 are written by the
    # batch-effect stage. When the run skipped that stage, none of them is
    # read and section 1 says so.
    batch_stage = stages['batch_effect']

    def find_batch_file(pattern):
        return None if batch_stage['skipped'] else find_file(results_dir, pattern)

    cell_overview_file = find_batch_file("*cell_overview*")
    if cell_overview_file:
        cell_overview = pd.read_csv(cell_overview_file)
        fig = plot_cell_overview(cell_overview)
        if fig:
            b64 = fig_to_base64(fig)
            sections.append(
                f'<h2>Spatial Overview</h2>\n'
                f'<img src="data:image/png;base64,{b64}" />\n'
            )

    # ==== Section 0b: Pipeline diagnostics ====
    if cell_overview_file:
        try:
            diag_df = pd.read_csv(cell_overview_file)
            polygons = load_annotation_polygons(results_dir)
            table = build_diagnostics_table(diag_df, polygons)
            dfig = plot_diagnostics(diag_df, polygons)
            db64 = fig_to_base64(dfig)
            sections.append(
                f'<h2>Pipeline diagnostics</h2>\n'
                f'<p style="font-size:13px;color:#444">Input-integrity checks. '
                f'These verify that tissue annotations were merged onto the '
                f'correct cells and in the correct coordinate space, and that '
                f'FOV assignment succeeded, before any downstream number is '
                f'interpreted.</p>\n'
                f'{table}\n'
                f'<img src="data:image/png;base64,{db64}" />\n'
            )
        except Exception as exc:
            sections.append(
                f'<h2>Pipeline diagnostics</h2>\n'
                f'<p style="color:#b42318">Diagnostics could not be generated: '
                f'{type(exc).__name__}: {exc}</p>\n'
            )

    # ==== Section 1: Batch Effect ====
    batch_summary_file = find_batch_file("*batch_effect_summary*")
    intercepts_file = find_batch_file("*random_intercepts*")
    fov_summary_file = find_batch_file("*fov_summary*")
    tissue_ls_file = find_batch_file("*tissue_ls*")

    batch_summary = pd.read_csv(batch_summary_file) if batch_summary_file else None
    
    # Benjamini-Hochberg correction of the LRT p-values across the fitted
    # layers only: a constant-sum or failed layer has no test and is not part
    # of the family.
    batch_classes = None
    grey_layers = constant_layers(batch_summary)
    if batch_summary is not None:
        batch_classes = layer_classes(batch_summary)
        batch_summary['response_class'] = batch_classes['response_class']
        batch_summary['fit_status'] = batch_classes['fit_status']
    if batch_summary is not None and 'lrt_pvalue' in batch_summary.columns:
        from statsmodels.stats.multitest import multipletests
        valid_mask = (batch_classes['fitted']
                      & batch_summary['lrt_pvalue'].notna()).to_numpy()
        batch_summary['lrt_qvalue'] = np.nan
        if valid_mask.sum() > 1:
            _, qvals, _, _ = multipletests(
                batch_summary.loc[valid_mask, 'lrt_pvalue'].values,
                method='fdr_bh'
            )
            batch_summary.loc[valid_mask, 'lrt_qvalue'] = qvals
        elif valid_mask.sum() == 1:
            batch_summary.loc[valid_mask, 'lrt_qvalue'] = \
                batch_summary.loc[valid_mask, 'lrt_pvalue']

    intercepts = pd.read_csv(intercepts_file) if intercepts_file else None
    fov_summary = pd.read_csv(fov_summary_file) if fov_summary_file else None
    tissue_ls = pd.read_csv(tissue_ls_file) if tissue_ls_file else None

    section_html = '<h2>1. FOV Batch Effect Evaluation</h2>\n'
    if batch_stage['skipped']:
        section_html += _not_computed_notice(batch_stage['reason'])
        section_status[SECTION_NAMES[0]] = 'not computed: ' + batch_stage['reason']
    elif batch_summary is None:
        section_html += _not_computed_notice(MISSING_INPUT['batch_effect'])
        section_status[SECTION_NAMES[0]] = 'not computed: ' + MISSING_INPUT['batch_effect']
    else:
        section_status[SECTION_NAMES[0]] = 'computed'

    # 1a. FOV heatmap and tissue barplot side by side
    fig_fov = plot_fov_heatmap(fov_summary)
    fig_tissue = plot_tissue_barplot(tissue_ls)
    if fig_fov or fig_tissue:
        section_html += '<div style="display:flex; gap:20px; flex-wrap:wrap; align-items:flex-start;">\n'
        if fig_fov:
            b64 = fig_to_base64(fig_fov)
            section_html += f'<div><h3>Mean Library Size per FOV</h3><img src="data:image/png;base64,{b64}" /></div>\n'
        if fig_tissue:
            b64 = fig_to_base64(fig_tissue)
            section_html += f'<div><h3>Mean Library Size per Tissue Region</h3><img src="data:image/png;base64,{b64}" /></div>\n'
        section_html += '</div>\n'

    # 1b. Delta-BIC of the fitted layers, by response class
    if batch_summary is not None:
        fig = plot_delta_bic(batch_summary)
        section_html += f'<h3>Delta-BIC: LR vs MELM</h3>\n'
        if fig:
            b64 = fig_to_base64(fig)
            section_html += f'<img src="data:image/png;base64,{b64}" />\n'
        failed_layers = batch_summary.loc[
            batch_classes['fit_status'].map(_status_key) == 'failed', 'layer'].tolist()
        n_family = int((batch_classes['fitted']
                        & batch_summary['lrt_pvalue'].notna()).sum()) \
            if 'lrt_pvalue' in batch_summary.columns else 0
        section_html += (
            f'<p style="font-size:12px;color:#555">Bars: the fitted layers. '
            f'The Pearson-residual layers are modelled on their per-cell mean '
            f'residual and form a group of their own. Markers: '
            f'Benjamini-Hochberg q of the likelihood-ratio test across the '
            f'{n_family} fitted layers (*** below 0.001, ** below 0.01, * below '
            f'0.05, n.s. otherwise).</p>\n')
        if grey_layers:
            section_html += f'<p>{no_variability_sentence(grey_layers)}</p>\n'
        if failed_layers:
            section_html += (
                f'<p style="color:#b42318"><b>Not fitted:</b> '
                f'{", ".join(failed_layers)} (see fit_status in the table '
                f'below).</p>\n')

        section_html += '<h3>Summary Table</h3>\n'
        summary_shown = summary_table_for_display(batch_summary).round(4)
        summary_css = summary_table_css(summary_shown)
        section_html += summary_shown.to_html(
            index=False, classes=['dataframe', SUMMARY_TABLE_CLASS], border=0,
            na_rep='')
        section_html += (
            f'<p style="font-size:12px;color:#555">Selected columns of '
            f'{os.path.basename(batch_summary_file)}; the file holds every '
            f'column. icc_reml is the FOV variance share, tau squared over tau '
            f'squared plus sigma squared.</p>\n')

    # 1c. Drift analysis
    sd_sentence = no_variability_sentence(grey_layers, 'SD of random intercepts')
    drift_comp_file = find_batch_file("*drift_comparison*")
    drift_intercepts_file = find_batch_file("*drift_intercepts*")
    fov_centers_row_file = find_batch_file("*fov_centers_row*")
    fov_centers_col_file = find_batch_file("*fov_centers_col*")

    if drift_comp_file and drift_intercepts_file:
        # Rasterized platform: merged 2x3 figure (schematic | drift | SD per direction)
        drift_comp = pd.read_csv(drift_comp_file)
        drift_int = pd.read_csv(drift_intercepts_file)
        centers_row = pd.read_csv(fov_centers_row_file) if fov_centers_row_file else None
        centers_col = pd.read_csv(fov_centers_col_file) if fov_centers_col_file else None

        fig = plot_drift_comparison(drift_comp, drift_int, intercepts,
                                    centers_row, centers_col,
                                    constant=grey_layers)
        if fig:
            b64 = fig_to_base64(fig)
            section_html += f'<h3>FOV Signal Drift & Random Intercept Variability</h3>\n'
            section_html += ('<p style="color:#555; font-size:12px;">'
                             'Because the true microscope acquisition order is unknown '
                             'for this platform, both row-primary and column-primary '
                             'rasterization orderings are evaluated. The ordering that '
                             'reveals a stronger drift (higher |r|) is more likely to '
                             'align with the actual scan direction.</p>\n')
            section_html += f'<img src="data:image/png;base64,{b64}" />\n'
            if grey_layers:
                section_html += f'<p>{sd_sentence}</p>\n'
    else:
        # Native FOV platform (CosMx): show standard drift + SD plot
        if intercepts is not None:
            fig = plot_drift_and_sd(intercepts, constant=grey_layers)
            if fig:
                b64 = fig_to_base64(fig)
                section_html += f'<h3>FOV Signal Drift & Random Intercept Variability</h3>\n'
                section_html += f'<img src="data:image/png;base64,{b64}" />\n'
                if grey_layers:
                    section_html += f'<p>{sd_sentence}</p>\n'

    sections.append(section_html)

    # ==== Section 2: Transformation Analysis ====
    trans_summary_file = find_file(results_dir, "*transformation_summary*")
    pc1_corr_file = find_file(results_dir, "*pc1_correlation*")

    trans_summary = pd.read_csv(trans_summary_file) if trans_summary_file else None
    pc1_corr = pd.read_csv(pc1_corr_file) if pc1_corr_file else None

    section_html = '<h2>2. Variance Stabilization Analysis</h2>\n'
    if trans_summary is None:
        section_html += _not_computed_notice(MISSING_INPUT['transformation'])
        section_status[SECTION_NAMES[1]] = 'not computed: ' + MISSING_INPUT['transformation']
    else:
        section_status[SECTION_NAMES[1]] = 'computed'

    # Heatmap of the binned CV
    if trans_summary is not None:
        fig = plot_transformation_heatmap(trans_summary, metric='binned_cv')
        if fig:
            b64 = fig_to_base64(fig)
            section_html += f'<h3>Binned CV of Variance</h3>\n'
            section_html += f'<img src="data:image/png;base64,{b64}" />\n'

    if pc1_corr is not None:
        fig = plot_pc1_heatmap(pc1_corr)
        if fig:
            b64 = fig_to_base64(fig)
            section_html += f'<h3>PC1-Mean Correlation</h3>\n'
            section_html += f'<img src="data:image/png;base64,{b64}" />\n'

    sections.append(section_html)

    # ==== Section 3: HVG Benchmark ====
    # Only the benchmark's own checkpoints are read (evaluation/hvg_benchmark/
    # checkpoints/*.csv): the batch-effect and transformation steps write
    # checkpoints of their own, which are not benchmark results. When the run
    # skipped the benchmark, the section says so and reads nothing.
    section_html = '<h2>3. HVG Selection Benchmark</h2>\n'
    hvg_stage = stages['hvg_benchmark']

    hvg_combined = None
    if hvg_stage['skipped']:
        section_html += _not_computed_notice(hvg_stage['reason'])
        section_status[SECTION_NAMES[2]] = 'not computed: ' + hvg_stage['reason']
    else:
        hvg_files = sorted(glob(os.path.join(results_dir, 'hvg_benchmark',
                                             'checkpoints', '*.csv')))
        hvg_dfs = []
        for f in hvg_files:
            try:
                hvg_dfs.append(pd.read_csv(f))
            except Exception:
                continue
        if hvg_dfs:
            hvg_combined = pd.concat(hvg_dfs, ignore_index=True)

    if hvg_combined is not None and not hvg_combined.empty:
        section_status[SECTION_NAMES[2]] = 'computed'
        # HVG vs random gene set comparison
        fig = plot_hvg_vs_random(hvg_combined)
        if fig:
            b64 = fig_to_base64(fig)
            section_html += f'<h3>HVG vs Random Gene Set: Clustering Stability</h3>\n'
            section_html += f'<img src="data:image/png;base64,{b64}" />\n'

        # Spatial coherence + AUROC side-by-side
        fig = plot_hvg_benchmark_panels(hvg_combined)
        if fig:
            b64 = fig_to_base64(fig)
            section_html += f'<img src="data:image/png;base64,{b64}" />\n'

        # Summary table
        cols_to_show = [c for c in [
            'layer', 'hvg_fraction', 'clustering_stability_median_ari',
            'hvg_stability', 'random_stability_mean',
            'spatial_coherence', 'marker_auroc_mean',
        ] if c in hvg_combined.columns]

        if cols_to_show:
            section_html += '<h3>Results Summary</h3>\n'
            section_html += hvg_combined[cols_to_show].round(4).to_html(
                index=False, classes='dataframe', border=0)
    elif not hvg_stage['skipped']:
        section_html += '<p>No HVG benchmark results found.</p>\n'
        section_status[SECTION_NAMES[2]] = 'not computed: ' + MISSING_INPUT['hvg_benchmark']

    sections.append(section_html)

    # ==== Section 4: Annotation Agreement ====
    ari_stage = stages['annotation_agreement']
    ari_file = None if ari_stage['skipped'] else _find_input(
        results_dir, 'annotation_agreement', '*pairwise_ari*', also_skip=('niche',))

    section_html = '<h2>4. Cell Type Annotation Agreement</h2>\n'
    if ari_stage['skipped']:
        section_html += _not_computed_notice(ari_stage['reason'])
        section_status[SECTION_NAMES[3]] = 'not computed: ' + ari_stage['reason']
    elif ari_file:
        ari_df = pd.read_csv(ari_file, index_col=0)
        fig = plot_ari_heatmap(ari_df)
        if fig:
            b64 = fig_to_base64(fig)
            section_html += f'<img src="data:image/png;base64,{b64}" />\n'
        section_html += '<h3>Pairwise ARI Matrix</h3>\n'
        section_html += ari_df.round(4).to_html(classes='dataframe', border=0)
        section_status[SECTION_NAMES[3]] = 'computed'
    else:
        section_html += '<p>No annotation agreement results found.</p>\n'
        section_status[SECTION_NAMES[3]] = 'not computed: ' + MISSING_INPUT['annotation_agreement']

    sections.append(section_html)

    # ==== Stages of this run, in the header: what was computed and what the
    #      configuration skipped, with the lists the workflow resolved ====
    def _stage_cell(stage):
        if stage['computed']:
            return "<span style='color:#1a7f37;font-weight:600'>computed</span>"
        return ("<span style='color:#b26a00;font-weight:600'>not computed</span>: "
                f"{stage['reason']}")
    stage_rows = ''.join(
        f"<tr><td style='padding:3px 10px'>{s['label']}</td>"
        f"<td style='padding:3px 10px'>{_stage_cell(s)}</td></tr>"
        for s in stages.values())
    config_bits = []
    for key, label in (('normalizations', 'normalization layers'),
                       ('hvg_fractions', 'HVG selection at the fractions'),
                       ('annotation_fractions',
                        'cell-type annotation and pathway analysis at the fractions')):
        if config.get(key):
            config_bits.append(f'{label}: {" ".join(config[key])}')
    config_html = (
        '<p class="meta"><b>Stages of this run</b>'
        + (' (' + '; '.join(config_bits) + ')' if config_bits else '')
        + ('. The stage flags were not passed by the workflow: the stages are '
           'inferred from the files found' if not flags_given else '')
        + '. Also written to <code>stages_computed.json</code> beside this report.</p>\n'
        "<table style='border-collapse:collapse;font-size:12px;margin:4px 0'>"
        f"{stage_rows}</table>\n")

    # ==== Assemble HTML ====
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <title>BISTRO diagnostic report: {dataset_name}</title>
    <style>
        body {{
            font-family: Arial, Helvetica, sans-serif;
            max-width: 1200px;
            margin: 0 auto;
            padding: 20px;
            background-color: #fafafa;
            color: #333;
            line-height: 1.5;
        }}
        h1 {{
            border-bottom: 3px solid #2c3e50;
            padding-bottom: 10px;
            color: #2c3e50;
        }}
        h2 {{
            color: #2c3e50;
            border-bottom: 1px solid #bdc3c7;
            padding-bottom: 5px;
            margin-top: 40px;
        }}
        h3 {{ color: #555; }}
        img {{
            max-width: 100%;
            height: auto;
            border: 1px solid #ddd;
            border-radius: 4px;
            margin: 10px 0;
        }}
        table.dataframe {{
            border-collapse: collapse;
            width: 100%;
            font-size: 12px;
            margin: 15px 0;
        }}
        table.dataframe th, table.dataframe td {{
            border: 1px solid #ddd;
            padding: 6px 10px;
            text-align: right;
        }}
        table.dataframe th {{
            background-color: #2c3e50;
            color: white;
        }}
        table.dataframe tr:nth-child(even) {{
            background-color: #f2f2f2;
        }}
        {summary_css}
        .meta {{
            color: #888;
            font-size: 12px;
        }}
    </style>
</head>
<body>
    <h1>BISTRO diagnostic report: {dataset_name}</h1>
    <p class="meta">Generated: {timestamp}</p>
    <p class="meta">
        BISTRO (Bias Identification in Spatial Transcriptomics) is an
        integrative preprocessing and diagnostic tool for iST data. This
        report is the output of its decision layer: for every preprocessing
        strategy run on this dataset it collects the diagnostics on FOV
        batch effects, variance stabilization, HVG selection, and cell type
        annotation consistency, to support choosing a pipeline for the
        dataset and the intended analysis.
    </p>
    {config_html}
    <hr>
    {''.join(sections)}
    <hr>
    <p class="meta">End of BISTRO report.</p>
</body>
</html>"""

    os.makedirs(os.path.dirname(os.path.abspath(output_html)), exist_ok=True)
    with open(output_html, 'w') as f:
        f.write(html)
    print(f"Report saved: {output_html}")

    # ==== stages_computed.json beside the report: the configuration the
    #      workflow passed, the stages, and the status of every section and
    #      of every decision block (the same statuses the report shows) ====
    stages_path = os.path.join(out_dir, 'stages_computed.json')
    payload = {
        'dataset': dataset_name,
        'generated': timestamp,
        'results_dir': os.path.abspath(results_dir),
        'pathway_dir': resolve_pathway_dir(results_dir, pathway_dir or None),
        'flags_from_workflow': flags_given,
        'configuration': {
            'skip_hvg_bench': config.get('skip_hvg_bench'),
            'skip_annotation': config.get('skip_annotation'),
            'skip_pathway': config.get('skip_pathway'),
            'skip_batch_effect': config.get('skip_batch_effect'),
            'skip_niche': config.get('skip_niche'),
            'fov_signals': config.get('fov_signals'),
            'hvg_threshold': config.get('hvg_threshold'),
            'normalizations': config.get('normalizations'),
            'hvg_fractions': config.get('hvg_fractions'),
            'annotation_fractions': config.get('annotation_fractions'),
        },
        'stages': stages,
        'report_sections': section_status,
        'decision_summary': decision_status,
    }
    with open(stages_path, 'w') as fh:
        json.dump(payload, fh, indent=2)
    print(f"Stages written: {stages_path}")


# ============================================================================
# CLI
# ============================================================================

def build_parser():
    p = argparse.ArgumentParser(description="BISTRO: Generate HTML Report",
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--results_dir", required=True)
    p.add_argument("--dataset_name", default="BISTRO")
    p.add_argument("--output_html", required=True)
    p.add_argument("--reference", default="",
                   help="benchmark reference table for the decision summary; "
                        "empty selects the newest reference/benchmark_reference_<date>.csv "
                        "shipped with the pipeline")
    p.add_argument("--pathway_dir", default="",
                   help="directory with the pathway tables (default: the pathway/ "
                        "folder beside results_dir)")
    p.add_argument("--bands", default="",
                   help="Supplementary Table 1 constants (default: decision_bands.json "
                        "beside this script)")
    p.add_argument("--skip_hvg_bench", default="",
                   help="'true' when the run skipped the HVG benchmark, 'false' when "
                        "it ran it; empty: inferred from the files")
    p.add_argument("--skip_annotation", default="",
                   help="'true' when the run skipped the cell-type annotation (and "
                        "with it the annotation agreement); empty: inferred")
    p.add_argument("--skip_pathway", default="",
                   help="'true' when the run skipped the pathway analysis; empty: inferred")
    p.add_argument("--skip_batch_effect", default="",
                   help="'true' when the run skipped the batch-effect evaluation (its "
                        "section, the spatial overview, the pipeline diagnostics and "
                        "decision blocks 1 and 2); empty: inferred")
    p.add_argument("--skip_niche", default="",
                   help="'true' when the run skipped the spatial niche "
                        "identification (decision block 7); empty: inferred")
    p.add_argument("--fov_signals", default="",
                   help="'true' when the run computed the per-FOV signal "
                        "diagnostic, 'false' when it did not (block 1 then "
                        "shows no signal table); empty: the table is shown "
                        "when its file exists")
    p.add_argument("--hvg_threshold", default="",
                   help="the configured HVG threshold (recorded; the HVG "
                        "fraction of the niche metrics)")
    p.add_argument("--normalizations", default="",
                   help="space-separated normalization layers the run computed "
                        "(recorded in stages_computed.json and in the report header)")
    p.add_argument("--hvg_fractions", default="",
                   help="space-separated HVG fractions of the HVG selection (recorded)")
    p.add_argument("--annotation_fractions", default="",
                   help="space-separated HVG fractions at which the annotation and "
                        "the pathway analysis ran (recorded)")
    return p

def main():
    args = build_parser().parse_args()
    config = {
        'skip_hvg_bench': parse_flag(args.skip_hvg_bench),
        'skip_annotation': parse_flag(args.skip_annotation),
        'skip_pathway': parse_flag(args.skip_pathway),
        'skip_batch_effect': parse_flag(args.skip_batch_effect),
        'skip_niche': parse_flag(args.skip_niche),
        'fov_signals': parse_flag(args.fov_signals),
        'hvg_threshold': float(args.hvg_threshold) if args.hvg_threshold.strip() else None,
        'normalizations': parse_list(args.normalizations),
        'hvg_fractions': parse_list(args.hvg_fractions),
        'annotation_fractions': parse_list(args.annotation_fractions),
    }
    generate_html_report(
        results_dir=args.results_dir,
        dataset_name=args.dataset_name,
        output_html=args.output_html,
        reference_path=args.reference,
        pathway_dir=args.pathway_dir,
        bands_path=args.bands,
        config=config)

if __name__ == "__main__":
    main()