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
    """
    HTML table of input-integrity checks with pass/warn/fail flags, and one
    sentence per check that warns or fails: (table_html, issues), each issue
    a pair (sentence, whether it concerns the tissue labels).
    """
    rows, issues = [], []
    n = len(df)

    def add(label, value, ok, warn=False, issue=None, labels=False):
        rows.append((label, value, _diag_flag(ok, warn=warn)))
        if (warn or not ok) and issue:
            issues.append((issue, labels))

    # ---- coordinates -------------------------------------------------------
    xr = (df['x'].min(), df['x'].max())
    yr = (df['y'].min(), df['y'].max())
    span_x, span_y = xr[1] - xr[0], yr[1] - yr[0]
    add("Cells plotted", f"{n:,}", n > 0, issue='The cell overview holds no cell.')
    add("Coordinate range (um)",
        f"x [{xr[0]:,.0f}, {xr[1]:,.0f}], y [{yr[0]:,.0f}, {yr[1]:,.0f}]",
        span_x > 0 and span_y > 0,
        issue='The cell coordinates have a zero range on one axis.')

    # ---- annotation coverage ----------------------------------------------
    if 'tissue' in df.columns:
        t = df['tissue'].astype(str)
        annotated = int(((~df['tissue'].isna()) & (t != 'None')).sum())
        pct = 100.0 * annotated / max(1, n)
        add("Cells with a tissue annotation", f"{annotated:,} of {n:,} ({pct:.1f}%)",
            pct >= 50, warn=(1 <= pct < 50), labels=True,
            issue=(f'Only {pct:.1f}% of the cells carry a tissue label: the annotation '
                   f'may be in another coordinate space or merged on another key.'
                   if pct >= 1 else
                   'Fewer than 1% of the cells carry a tissue label: the annotation '
                   'did not reach the cells.'))
        ncat = df.loc[(~df['tissue'].isna()) & (t != 'None'), 'tissue'].nunique()
        add("Distinct tissue categories", f"{ncat}", ncat > 0, labels=True,
            issue='No tissue category was found among the cells.')

        obs, chance = _annotation_coherence(df)
        if obs is not None:
            warn = chance + 0.05 < obs < 0.7
            add("Annotation spatial coherence",
                f"{obs:.3f} (chance {chance:.3f}) over 15 nearest neighbours",
                obs >= 0.7, warn=warn, labels=True,
                issue=(f'The tissue labels are less spatially contiguous than tissue '
                       f'regions usually are: on average {obs:.0%} of the 15 nearest '
                       f'neighbours of a cell share its label (the check passes at 70%; '
                       f'labels placed at random give {chance:.0%}). Check that the '
                       f'labels were merged onto the right cells before reading the '
                       f'results that use them.'
                       if warn else
                       f'The tissue labels are no more spatially contiguous than labels '
                       f'placed at random ({obs:.0%} of the 15 nearest neighbours of a '
                       f'cell share its label, against {chance:.0%} at random): they were '
                       f'probably merged onto the wrong cells, and the results that use '
                       f'them do not hold.'))

    # ---- FOVs --------------------------------------------------------------
    if 'fov' in df.columns and df['fov'].notna().any():
        nf = df['fov'].nunique()
        per = df.groupby('fov').size()
        add("Fields of view in the plotted cells", f"{nf:,}", nf > 0)
        add("Cells per FOV (plotted subsample)",
            f"min {per.min():,}, median {int(per.median()):,}, max {per.max():,}",
            per.min() > 0)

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
        add("Annotation polygon bounds (um)",
            f"x [{pb[0]:,.0f}, {pb[2]:,.0f}], y [{pb[1]:,.0f}, {pb[3]:,.0f}]", True)
        if inside is not None:
            add("Sampled cells falling inside a polygon", f"{inside:.1f}%",
                inside >= 50, warn=(1 <= inside < 50), labels=True,
                issue=(f'Only {inside:.1f}% of the sampled cells fall inside an '
                       f'annotation polygon: the polygons may be in other units than '
                       f'the cells.' if inside >= 1 else
                       'Fewer than 1% of the sampled cells fall inside an annotation '
                       'polygon: the polygons and the cells are not in the same space.'))

    body = "\n".join(
        f"<tr><td style='padding:4px 12px'>{k}</td>"
        f"<td style='padding:4px 12px'><code>{v}</code></td>"
        f"<td style='padding:4px 12px'>{f}</td></tr>"
        for k, v, f in rows)
    table = (
        "<table class='plain'>"
        "<tr><th style='text-align:left;padding:4px 12px'>Check</th>"
        "<th style='text-align:left;padding:4px 12px'>Value</th>"
        "<th style='text-align:left;padding:4px 12px'>Status</th></tr>"
        f"{body}</table>")
    return table, issues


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
                label='unannotated' if len(ann) < len(df) else '_nolegend_',
                rasterized=True)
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

def fov_tile_size(x, y):
    """
    Width and height of the FOV tiles, from the spacing of the FOV centres.

    The centres are the mean positions of the cells of each FOV, so on most
    platforms they do not lie on an exact grid. The scale is the median
    distance from each centre to its eight nearest centres. Along each axis the
    tile is the median distance to the nearest centre in the same row (or
    column), that is, a centre less than half the scale away on the other
    axis. An axis on which fewer than a quarter of the FOVs have such a
    neighbour takes the size of the other axis. When neither axis has one,
    both take the median distance to the nearest centre, measured as the
    larger of the two axis differences.
    """
    from scipy.spatial import cKDTree
    pts = np.column_stack([np.asarray(x, float), np.asarray(y, float)])
    pts = pts[np.isfinite(pts).all(axis=1)]
    if len(pts) < 2:
        return 1.0, 1.0
    # the nine nearest centres hold the row and column neighbours of a grid
    k = min(9, len(pts))
    tree = cKDTree(pts)
    dist, idx = tree.query(pts, k=k)
    positive = dist[:, 1:][dist[:, 1:] > 0]
    scale = float(np.median(positive)) if positive.size else np.nan
    if not np.isfinite(scale) or scale <= 0:
        span = float(np.ptp(pts, axis=0).max())
        side = span / max(np.sqrt(len(pts)), 1.0) if span > 0 else 1.0
        return side, side
    diff = pts[idx[:, 1:]] - pts[:, None, :]
    sizes, spreads = [None, None], []
    for axis, (along, across) in enumerate(((0, 1), (1, 0))):
        gap = np.abs(diff[..., along])
        same_line = (np.abs(diff[..., across]) < scale / 2) & (gap > 0)
        gap = np.where(same_line, gap, np.inf).min(axis=1)
        gap = gap[np.isfinite(gap)]
        if len(gap) >= len(pts) / 4:
            sizes[axis] = float(np.median(gap))
            spreads.append(float(np.subtract(*np.percentile(gap, [75, 25])))
                           / sizes[axis])
    if sizes[0] is None and sizes[1] is None:
        # distance to the nearest centre as the larger of the two axis
        # differences: squares of that side do not cover the nearest square
        cheb = tree.query(pts, k=k, p=np.inf)[0][:, 1:]
        cheb = np.where(cheb > 0, cheb, np.inf).min(axis=1)
        side = float(np.median(cheb[np.isfinite(cheb)]))
        return side, side
    if sizes[0] is None:
        sizes[0] = sizes[1]
    if sizes[1] is None:
        sizes[1] = sizes[0]
    # centres off a grid on either axis (cell centroids): both sides smaller
    # by the same factor, so that neighbouring tiles do not cover each other
    shrink = 0.85 if spreads and max(spreads) > 0.05 else 1.0
    return sizes[0] * shrink, sizes[1] * shrink


def fov_tile_sizes(x, y, dx, dy, floor=0.5, tol=0.99):
    """
    Width and height of each FOV tile: the common size (dx, dy), except where
    two centres are closer than one tile on both axes. Such a pair is
    separated along the axis on which its centres are farther apart, relative
    to the tile size: both tiles narrow on that axis to the distance between
    the centres, but not below floor times the common size. The factor tol
    keeps tiles on an exact grid at full size.
    """
    from scipy.spatial import cKDTree
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    w = np.full(len(x), float(dx))
    h = np.full(len(x), float(dy))
    if len(x) < 2 or dx <= 0 or dy <= 0:
        return w, h
    # in units of the tile, a pair closer than tol on both axes
    scaled = np.column_stack([x / dx, y / dy])
    for i, j in cKDTree(scaled).query_pairs(r=tol, p=np.inf):
        gx, gy = abs(scaled[i, 0] - scaled[j, 0]), abs(scaled[i, 1] - scaled[j, 1])
        if gx >= tol or gy >= tol:
            continue
        if gx >= gy:
            side = max(gx, floor) * dx
            w[i], w[j] = min(w[i], side), min(w[j], side)
        else:
            side = max(gy, floor) * dy
            h[i], h[j] = min(h[i], side), min(h[j], side)
    return w, h


def plot_fov_heatmap(fov_df):
    """Map of the mean library size per FOV: one tile per FOV at its position,
    labelled with its number when the labels fit."""
    if fov_df is None or fov_df.empty:
        return None
    if 'fov_center_x_um' not in fov_df.columns or 'fov_center_y_um' not in fov_df.columns:
        return None

    fov_df = fov_df[np.isfinite(fov_df['fov_center_x_um'].astype(float))
                    & np.isfinite(fov_df['fov_center_y_um'].astype(float))]
    if fov_df.empty:
        return None
    x = fov_df['fov_center_x_um'].to_numpy(float)
    y = fov_df['fov_center_y_um'].to_numpy(float)
    dx, dy = fov_tile_size(x, y)
    w, h = fov_tile_sizes(x, y, dx, dy)
    width_um = (x.max() - x.min()) + dx
    height_um = (y.max() - y.min()) + dy
    fig_w = 11.0
    map_w = fig_w - 1.6
    fig_h = float(np.clip(map_w * height_um / max(width_um, 1e-9) + 0.9, 4.0, 12.0))
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    norm = mcolors.Normalize(vmin=fov_df['mean_ls'].min(), vmax=fov_df['mean_ls'].max())
    cmap = plt.cm.viridis

    for xi, yi, wi, hi, value in zip(x, y, w, h, fov_df['mean_ls']):
        ax.add_patch(Rectangle((xi - wi / 2, yi - hi / 2), wi, hi, linewidth=0.4,
                               edgecolor='white', facecolor=cmap(norm(value))))
    ax.set_xlim(x.min() - dx, x.max() + dx)
    ax.set_ylim(y.min() - dy, y.max() + dy)
    ax.set_aspect('equal')
    ax.axis('off')

    # FOV numbers, when a tile is wide enough for three digits that stay
    # readable once the page scales the figure to its column (about 0.7)
    fig.canvas.draw()
    bbox = ax.get_window_extent()
    points_per_um = min(bbox.width / (2 * dx + x.max() - x.min()),
                        bbox.height / (2 * dy + y.max() - y.min())) * 72 / fig.dpi
    fontsize = min(9.0, 0.28 * min(dx, dy) * points_per_um)
    if 'fov' in fov_df.columns and fontsize >= 5.5:
        for xi, yi, fov, value in zip(x, y, fov_df['fov'], fov_df['mean_ls']):
            r, g, b, _ = cmap(norm(value))
            ink = 'black' if 0.299 * r + 0.587 * g + 0.114 * b > 0.55 else 'white'
            ax.text(xi, yi, str(fov), ha='center', va='center', fontsize=fontsize,
                    color=ink)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    plt.colorbar(sm, ax=ax, fraction=0.035, pad=0.02, label='mean library size of the FOV')
    ax.set_title(f'Mean library size per FOV ({len(fov_df):,} FOVs)', fontsize=12)
    plt.tight_layout()
    return fig


def plot_tissue_barplot(tissue_df):
    """Vertical barplot of mean library size per tissue region."""
    if tissue_df is None or tissue_df.empty:
        return None

    df = tissue_df.sort_values('mean_ls', ascending=False).copy()
    df['tissue_region'] = df['tissue_region'].astype(str).replace(
        {'nan': 'unannotated', 'None': 'unannotated', '': 'unannotated'})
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
# Maps of cell types and niches
# ----------------------------------------------------------------------------
# Cell positions come from the cell overview of the batch-effect stage when it
# carries the cell identifiers (column cell_ID), otherwise from the metadata
# table of the normalization step (norm/*_metadata.csv, first column the cell
# identifier, positions in x_global_um and y_global_um). The labels of the
# annotation and of the niche step are joined on the identifier.

MAP_MAX_CELLS = 40000


def load_cell_positions(results_dir, cell_overview=None, max_cells=MAP_MAX_CELLS,
                        seed=0):
    """Cell positions indexed by cell identifier, at most max_cells cells
    drawn at random with a fixed seed; None when no source holds both. The
    number of cells with a position before the draw is in attrs['n_total']."""
    pos = None
    if cell_overview is not None and 'cell_ID' in cell_overview.columns:
        pos = cell_overview.set_index(cell_overview['cell_ID'].astype(str))[['x', 'y']]
    else:
        parent = os.path.dirname(os.path.abspath(results_dir.rstrip(os.sep)))
        tables = (sorted(glob(os.path.join(parent, 'norm', '*filtered_filtered_metadata.csv')))
                  or sorted(glob(os.path.join(parent, 'norm', '*_metadata.csv'))))
        for path in tables:
            try:
                head = pd.read_csv(path, nrows=0)
            except Exception:
                continue
            if not {'x_global_um', 'y_global_um'}.issubset(head.columns):
                continue
            cols = [head.columns[0], 'x_global_um', 'y_global_um']
            table = pd.read_csv(path, usecols=cols, dtype={head.columns[0]: str})
            pos = table.set_index(cols[0]).rename(
                columns={'x_global_um': 'x', 'y_global_um': 'y'})
            break
    if pos is None or pos.empty:
        return None
    pos = pos.dropna()
    pos.index = pos.index.astype(str)
    n_total = len(pos)
    if len(pos) > max_cells:
        pos = pos.iloc[np.sort(np.random.default_rng(seed).choice(
            len(pos), size=max_cells, replace=False))]
    pos.attrs['n_total'] = n_total
    return pos


def _category_colors(categories):
    """One colour per category, the same for a category in every panel: the
    dark shades of tab20 first, then its light shades, then tab20b and tab20c.
    Greys are left out, because grey marks the cells without a label."""
    tab20 = [mcolors.to_hex(c) for c in plt.get_cmap('tab20').colors]
    hues = [i for i in range(20) if i not in (14, 15)]
    base = ([tab20[i] for i in hues if i % 2 == 0]
            + [tab20[i] for i in hues if i % 2 == 1]
            + [mcolors.to_hex(c) for c in plt.get_cmap('tab20b').colors]
            + [mcolors.to_hex(c) for c in plt.get_cmap('tab20c').colors[:16]])
    if len(categories) > len(base):
        base = [mcolors.to_hex(plt.cm.hsv(i / len(categories)))
                for i in range(len(categories))]
    return dict(zip(categories, base))


# run_insitutype.R puts this prefix before the cell types of an .rds reference
REFERENCE_PREFIX = 'Reference_'


def _shared_prefix(names):
    """REFERENCE_PREFIX when every label other than 'undefined' starts with it,
    else ''."""
    names = [str(n) for n in names if str(n) != 'undefined']
    if names and all(n.startswith(REFERENCE_PREFIX) and n != REFERENCE_PREFIX
                     for n in names):
        return REFERENCE_PREFIX
    return ''


def _short_label(name, prefix):
    name = str(name)
    return name[len(prefix):] if prefix and name.startswith(prefix) and name != prefix else name


def plot_label_maps(positions, labels_by_layer, title, shared_legend=True):
    """
    One map per normalization layer, the cells coloured by their label.

    shared_legend: the labels mean the same in every panel (cell types), so
    one colour per label and one legend; otherwise (niches, numbered per
    layer) each panel colours its own labels and there is no legend.
    """
    layers = [l for l in labels_by_layer if labels_by_layer[l] is not None]
    if positions is None or not layers:
        return None
    ncols = min(4, len(layers))
    nrows = int(math.ceil(len(layers) / ncols))
    xr = positions['x'].max() - positions['x'].min()
    yr = positions['y'].max() - positions['y'].min()
    panel_w = 3.4
    panel_h = float(np.clip(panel_w * yr / max(xr, 1e-9), 1.6, 4.5))
    colors = None
    if shared_legend:
        # the same colours as the composition plot: labels by their number of
        # cells over all layers
        counts = pd.concat([labels_by_layer[l] for l in layers]).value_counts()
        colors = _category_colors(list(counts.index))
    # legend below the panels: about 0.17 inch per row of six entries
    legend_rows = int(math.ceil(len(colors) / 6)) if colors else 0
    legend_h = 0.17 * legend_rows + 0.25 if legend_rows else 0.0
    fig_h = panel_h * nrows + 0.6 + legend_h
    fig, axes = plt.subplots(nrows, ncols, figsize=(panel_w * ncols, fig_h), squeeze=False)
    size = float(np.clip(20000 / max(len(positions), 1), 0.5, 6))
    for ax, layer in zip(axes.ravel(), layers):
        lab = labels_by_layer[layer].reindex(positions.index)
        shown = lab.notna()
        ax.scatter(positions.loc[~shown, 'x'], positions.loc[~shown, 'y'], s=size,
                   color='#dddddd', linewidths=0, rasterized=True)
        if shared_legend:
            c = lab[shown].map(colors)
        else:
            own = _category_colors(sorted(lab[shown].unique(), key=str))
            c = lab[shown].map(own)
        ax.scatter(positions.loc[shown, 'x'], positions.loc[shown, 'y'], s=size,
                   c=list(c), linewidths=0, rasterized=True)
        ax.set_title(layer, fontsize=9, pad=4)
        ax.set_aspect('equal')
        ax.axis('off')
    for ax in axes.ravel()[len(layers):]:
        ax.axis('off')
    if shared_legend and colors:
        from matplotlib.lines import Line2D
        prefix = _shared_prefix(colors)
        handles = [Line2D([0], [0], marker='o', linestyle='', markersize=6,
                          markerfacecolor=col, markeredgewidth=0,
                          label=_short_label(name, prefix))
                   for name, col in colors.items()]
        fig.legend(handles=handles, loc='lower center', ncol=min(6, len(handles)),
                   fontsize=7, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle(title, fontsize=11)
    plt.tight_layout(rect=(0, legend_h / fig_h, 1, 1 - 0.4 / fig_h), h_pad=1.5)
    return fig


def plot_label_composition(labels_by_layer, title):
    """Share of each label per normalization layer, one horizontal bar each."""
    layers = [l for l in labels_by_layer if labels_by_layer[l] is not None]
    if not layers:
        return None
    shares = pd.DataFrame({l: labels_by_layer[l].value_counts(normalize=True)
                           for l in layers}).fillna(0.0).T
    order = pd.concat([labels_by_layer[l] for l in layers]).value_counts().index
    shares = shares[order]
    colors = _category_colors(list(order))
    prefix = _shared_prefix(order)
    # legend below the axes: about 0.17 inch per row of six entries
    legend_h = 0.17 * int(math.ceil(len(order) / 6)) + 0.25
    fig_h = 0.38 * len(layers) + 1.3 + legend_h
    fig, ax = plt.subplots(figsize=(10, fig_h))
    left = np.zeros(len(layers))
    for name in order:
        ax.barh(range(len(layers)), shares[name].to_numpy(), left=left,
                color=colors[name], edgecolor='white', linewidth=0.3,
                label=_short_label(name, prefix))
        left += shares[name].to_numpy()
    ax.set_yticks(range(len(layers)))
    ax.set_yticklabels(layers, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xlabel('share of the cells')
    ax.set_title(title, fontsize=11)
    handles, names = ax.get_legend_handles_labels()
    fig.legend(handles, names, loc='lower center', bbox_to_anchor=(0.5, 0.0),
               ncol=min(6, len(order)), fontsize=7, frameon=False)
    plt.tight_layout(rect=(0, legend_h / fig_h, 1, 1))
    return fig


def read_annotations(annotation_dir, hvg_threshold=None):
    """
    Cell-type labels per layer from annotation/<fraction>_HVG_<layer>_annotation.csv
    at one HVG fraction: hvg_threshold when the run annotated at it, else the
    largest fraction below 1.0, else 1.0. Returns (fraction, {layer: labels}).
    """
    files = glob(os.path.join(annotation_dir, '*_HVG_*_annotation.csv'))
    by_frac = {}
    for path in files:
        m = re.match(r'^([0-9.]+)_HVG_(.+)_annotation\.csv$', os.path.basename(path))
        if m:
            by_frac.setdefault(float(m.group(1)), {})[m.group(2)] = path
    if not by_frac:
        return None, {}
    fracs = sorted(by_frac)
    if hvg_threshold is not None and any(abs(f - hvg_threshold) < 1e-9 for f in fracs):
        frac = next(f for f in fracs if abs(f - hvg_threshold) < 1e-9)
    else:
        below = [f for f in fracs if f < 1.0]
        frac = below[-1] if below else fracs[-1]
    labels = {}
    for layer in [l for l in NORM_ORDER if l in by_frac[frac]] + \
            sorted(l for l in by_frac[frac] if l not in NORM_ORDER):
        try:
            table = pd.read_csv(by_frac[frac][layer], index_col=0)
        except Exception:
            continue
        col = 'sup.clust' if 'sup.clust' in table.columns else table.columns[0]
        series = table[col].astype(str)
        series.index = series.index.astype(str)
        labels[canonical_layer(layer)] = series
    return frac, labels


def ari_fraction(path):
    """The HVG fraction of an annotation agreement file
    (<dataset>_pairwise_ari_<fraction>.csv, written at the HVG threshold), or
    None."""
    m = re.search(r'_pairwise_ari_([0-9.]+)\.csv$', os.path.basename(str(path or '')))
    try:
        return float(m.group(1)) if m else None
    except ValueError:
        return None


def read_annotation_reference(annotation_dir):
    """The reference profile of the cell-type annotation, from the record the
    annotation step writes (annotation/*_insitutype_inputs.tsv): its file name
    and its number of cell types, or None."""
    rows = []
    for path in glob(os.path.join(annotation_dir, '*_insitutype_inputs.tsv')):
        try:
            rows.append(pd.read_csv(path, sep='\t'))
        except Exception:
            continue
    if not rows:
        return None
    table = pd.concat(rows, ignore_index=True)
    if 'reference' not in table.columns:
        return None
    names = sorted(set(table['reference'].dropna().astype(str)))
    types = sorted(set(table['reference_types'].dropna().astype(int))) \
        if 'reference_types' in table.columns else []
    return {'names': names, 'types': types}


def read_niche_labels(niche_dir, setting):
    """Niche labels per layer at one (lambda, resolution) setting of the grid."""
    labels = {}
    pattern = re.compile(r'_niche_labels_(.+)_lambda([0-9.]+)_res([0-9.]+)\.csv$')
    for path in sorted(glob(os.path.join(niche_dir, '*_niche_labels_*.csv'))):
        m = pattern.search(os.path.basename(path))
        if not m or (float(m.group(2)), float(m.group(3))) != setting:
            continue
        try:
            table = pd.read_csv(path, dtype={'cell_ID': str})
        except Exception:
            continue
        if not {'cell_ID', 'niche'}.issubset(table.columns):
            continue
        labels[canonical_layer(m.group(1))] = table.set_index('cell_ID')['niche'].astype(str)
    order = [l for l in NORM_ORDER if l in labels] + sorted(l for l in labels if l not in NORM_ORDER)
    return {l: labels[l] for l in order}


# ----------------------------------------------------------------------------
# The model of the batch-effect stage
# ----------------------------------------------------------------------------
RESPONSE_TEXT = {'log1p_rowsum': 'log(1 + library size)',
                 'mean_residual_clipped': 'per-cell mean residual'}


def model_formulas(row):
    """The fitted model (MELM, mixed-effects linear model) and the model it is
    compared with, as formulas, for one row of the batch-effect summary."""
    response = RESPONSE_TEXT.get(str(row.get('response')), str(row.get('response')))
    fixed = str(row.get('fixed_effect_column') or 'tissue_annotations')
    vc = row.get('vc_column')
    vc = '' if vc is None or (isinstance(vc, float) and not np.isfinite(vc)) else str(vc)
    structure = str(row.get('model_structure') or 'fov')
    if vc and structure.startswith('fov_in_'):
        return (f'{response} ~ {fixed} + (1 | {vc}) + (1 | {vc}:FOV)',
                f'{response} ~ {fixed} + (1 | {vc})')
    return f'{response} ~ {fixed} + (1 | FOV)', f'{response} ~ {fixed}'


def layer_order_key(layer):
    """Sort key of a layer name: the position in NORM_ORDER, unknown layers
    after the known ones (a stable sort keeps their order)."""
    rank = {name: i for i, name in enumerate(NORM_ORDER)}
    return rank.get(canonical_layer(layer), len(rank))


def model_table_html(batch_summary):
    """One row per group of layers that share a model, the layers and the
    groups in the order of NORM_ORDER."""
    if batch_summary is None or 'response_class' not in batch_summary.columns:
        return ''
    groups = {}
    for _, r in batch_summary.iterrows():
        layer = canonical_layer(r['layer'])
        if str(r['response_class']) == 'constant_sum':
            key = ('the same total in every cell', 'not fitted', '')
        else:
            melm, lr = model_formulas(r)
            key = (RESPONSE_TEXT.get(str(r.get('response')), str(r.get('response'))), melm, lr)
        groups.setdefault(key, []).append(layer)
    ordered = sorted(groups.items(),
                     key=lambda item: min(layer_order_key(l) for l in item[1]))
    body = ''.join(
        f'<tr><td>{_esc(", ".join(sorted(layers, key=layer_order_key)))}</td>'
        f'<td>{_esc(resp)}</td><td><code>{_esc(melm)}</code></td>'
        f'<td>{"<code>" + _esc(lr) + "</code>" if lr else ""}</td></tr>\n'
        for (resp, melm, lr), layers in ordered)
    return ('<table class="plain"><tr><th>Layers</th><th>Response</th>'
            '<th>Model with a FOV effect (MELM)</th><th>Compared with</th></tr>\n'
            + body + '</table>\n')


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
    return (f'Grey rows ({", ".join(canonical_layer(l) for l in layers)}): '
            f'these layers give every cell '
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
    its label and the layer names in the dotted form of canonical_layer. The
    summary itself is not changed."""
    shown = [c for c in columns if c in summary_df.columns]
    table = summary_df[shown].copy()
    if 'fit_status' in table.columns:
        table['fit_status'] = table['fit_status'].replace(FIT_STATUS_DISPLAY)
    if 'layer' in table.columns:
        table['layer'] = table['layer'].map(canonical_layer)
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
    ax1.set_xlabel('FOV index (rank of the FOV in the FOV order)')
    if target in lib_layers:
        from matplotlib.ticker import FuncFormatter
        ax1.yaxis.set_major_formatter(FuncFormatter(
            lambda val, _pos: f'{100.0 * (np.exp(val) - 1.0):+.0f}%'))
        ax1.set_ylabel('Relative bias, 100 (exp(u_j) - 1) %  (u_j on a linear axis)')
    else:
        ax1.set_ylabel('Random intercept u_j (per-cell mean residual)')
    ax1.set_title(f'FOV Signal Drift (layer: {canonical_layer(target)}){stats_line}',
                  fontsize=11)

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

    centers = centers[np.isfinite(centers['fov_center_x_um'])
                      & np.isfinite(centers['fov_center_y_um'])]
    n_fovs = len(centers)
    dx, dy = fov_tile_size(centers['fov_center_x_um'], centers['fov_center_y_um'])
    widths, heights = fov_tile_sizes(centers['fov_center_x_um'],
                                     centers['fov_center_y_um'], dx, dy)

    for (_, row), w, h in zip(centers.iterrows(), widths, heights):
        x = row['fov_center_x_um'] - w / 2
        y = row['fov_center_y_um'] - h / 2
        color = cmap(norm(row['fov']))
        rect = Rectangle((x, y), w, h, linewidth=0.3,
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
    ax.set_xlabel('FOV index (scan order)', fontsize=8)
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
    ax.set_yticklabels([canonical_layer(l) for l in
                        list(sd_per_layer['layer']) + list(constant)])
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

# Names of the transformations on the page; the tables keep the identifiers.
TRANSFORM_DISPLAY = {'raw': 'no transformation', 'sqrt': 'square root',
                     'pearson_residuals': 'Pearson residuals'}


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
    ax.set_xticklabels([TRANSFORM_DISPLAY.get(c, c) for c in col_order],
                       rotation=45, ha='right', fontsize=7)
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
    # colour by the absolute value: a strong negative correlation ties PC1 to
    # expression level as much as a strong positive one
    im = ax.imshow(np.abs(pivot.values), aspect='auto', cmap='RdYlGn_r',
                   vmin=0, vmax=1)
    ax.set_xticks(range(len(col_order)))
    ax.set_xticklabels([TRANSFORM_DISPLAY.get(c, c) for c in col_order],
                       rotation=45, ha='right', fontsize=7)
    ax.set_yticks(range(len(row_order)))
    ax.set_yticklabels(row_order, fontsize=7)

    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            val = pivot.values[i, j]
            if np.isfinite(val):
                ax.text(j, i, f'{val:.2f}', ha='center', va='center', fontsize=6)

    plt.colorbar(im, ax=ax, shrink=0.8, label='|Spearman r(mean, |PC1 loading|)|')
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
    has_coherence = ('spatial_coherence' in hvg_df.columns
                     and hvg_df['spatial_coherence'].notna().any())
    has_auroc = ('marker_auroc_mean' in hvg_df.columns
                 and hvg_df['marker_auroc_mean'].notna().any())

    if not has_coherence and not has_auroc:
        return None

    n_panels = int(has_coherence) + int(has_auroc)
    fig, axes = plt.subplots(1, n_panels, figsize=(7 * n_panels, 5), squeeze=False)
    axes = list(axes[0]) if n_panels == 2 else (
        [axes[0][0], None] if has_coherence else [None, axes[0][0]])

    # one colour per layer, eleven or more distinct ones
    layers = sorted(hvg_df['layer'].unique())
    cmap = plt.colormaps['tab20']
    color_map = {l: cmap(i % 20) for i, l in enumerate(layers)}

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
    ('goal_metrics', 'Spatial coherence and marker AUROC', 'skip_goal_metrics'),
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
                             'folder (the annotation step did not run or did not finish)'),
    'pathway': ('no pathway_analysis_top_<fraction>_HVG_Hallmarks.csv in the '
                'pathway folder (the pathway step did not run or did not finish)'),
    'niche': ('no niche/*_niche_summary_*.csv under the evaluation folder '
              '(the niche step did not run or did not finish)'),
    'goal_metrics': ('no goal_metrics/checkpoints/*.csv under the evaluation '
                     'folder (neither the HVG benchmark nor the goal-metrics step ran to the end)'),
}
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


# The columns of the checkpoints that hold spatial coherence and marker AUROC,
# and the reader-facing reason of a goal metric without any value in the
# files that were found.
GOAL_COLUMNS = (('spatial_coherence', 'spatial_coherence'),
                ('marker_auroc_mean', 'marker_auroc'))
GOAL_METRIC_MISSING = {
    'spatial_coherence': 'no spatial coherence in the checkpoints (it needs cell '
                         'coordinates)',
    'marker_auroc': ('no marker AUROC in the checkpoints (it needs reference '
                     'cell-type labels on at least 50 cells: referenceAnnotation, '
                     'or the InSituType annotation of raw counts at 100% HVGs)'),
    'pathway_neutrality': ('no share of flagged Hallmark gene sets in the pathway '
                           'tables (it needs an HVG fraction below 100%)'),
}


def _goal_values(files):
    """Which goal metrics the checkpoint files hold a value of, and the first
    error text of the rows: ({metric: True/False}, error or None)."""
    has = {metric: False for _, metric in GOAL_COLUMNS}
    error = None
    for path in files:
        try:
            table = pd.read_csv(path)
        except Exception:
            continue
        for column, metric in GOAL_COLUMNS:
            if column in table.columns and \
                    pd.to_numeric(table[column], errors='coerce').notna().any():
                has[metric] = True
        if error is None and 'error' in table.columns:
            errors = table['error'].dropna().astype(str)
            error = errors.iloc[0] if len(errors) else None
    return has, error


def _goal_layer_status(frame):
    """Every layer of the goal-metric rows (column layer_c), mapped to the
    error text of its rows or ''."""
    out = {}
    for _, r in frame.iterrows():
        error = r.get('error') if 'error' in frame.columns else None
        error = str(error) if error is not None and pd.notna(error) else ''
        out[r['layer_c']] = out.get(r['layer_c']) or error
    return out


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
    goal = sorted(glob(os.path.join(results_dir, 'goal_metrics', 'checkpoints', '*.csv')))
    found['goal_metrics'] = os.path.dirname(goal[0]) if goal else None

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
                reason += f' [inferred from the files: {flag} was not passed]'
        stages[key] = {'label': label, 'skipped': skipped, 'computed': computed,
                       'reason': reason, 'source': source}
    # spatial coherence and marker AUROC are part of the HVG benchmark; the
    # separate step computes them only when the benchmark is skipped
    if stages['hvg_benchmark']['computed']:
        stages['goal_metrics'].update(skipped=False, computed=True, reason=None,
                                      source=stages['hvg_benchmark']['source'])
        goal_files, where = checkpoints, 'hvg_benchmark/checkpoints'
    elif config.get('skip_hvg_bench') is False:
        # the scheduled HVG benchmark computes them and the step does not run
        stages['goal_metrics'].update(
            skipped=True, computed=False, source=None,
            reason='part of the HVG benchmark, which left no output: '
                   + str(stages['hvg_benchmark']['reason']))
        goal_files, where = [], None
    else:
        goal_files = goal if stages['goal_metrics']['computed'] else []
        where = 'goal_metrics/checkpoints'
    if goal_files:
        has, error = _goal_values(goal_files)
        if not any(has.values()):
            stages['goal_metrics'].update(
                computed=False, source=None,
                reason=(f'the checkpoints ({where}/*.csv) hold no spatial coherence '
                        f'or marker AUROC value' + (f' ({error})' if error else '')))
        else:
            lacking = [GOAL_METRIC_MISSING[m] for m, ok in has.items() if not ok]
            if lacking:
                stages['goal_metrics']['partial'] = '; '.join(lacking)
    return stages


def _not_computed_notice(reason):
    return (f'<div class="box note"><b>Not computed:</b> {_reason_text(reason)}.</div>\n')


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
            inputs['hvg_benchmark']['layers'] = _goal_layer_status(hvg)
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

    # ---- spatial coherence and marker AUROC without the benchmark ----------
    # When the run skipped the HVG benchmark, the step goal_metrics computes
    # its Phase 4 alone at the HVG threshold and writes rows in the format of
    # the benchmark checkpoints; when the benchmark ran, its rows hold them.
    if inputs['hvg_benchmark']['found']:
        inputs['goal_metrics'] = dict(inputs['hvg_benchmark'], source='hvg_benchmark')
    elif 'goal_metrics' in skipped:
        inputs['goal_metrics'] = {'found': False, 'path': None,
                                  'reason': skipped['goal_metrics']}
    else:
        goal_files = sorted(glob(os.path.join(results_dir, 'goal_metrics',
                                              'checkpoints', '*.csv')))
        frames = []
        for f in goal_files:
            try:
                frames.append(pd.read_csv(f))
            except Exception:
                continue
        goal = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
        if goal.empty or 'hvg_fraction' not in goal.columns:
            inputs['goal_metrics'] = {'found': False, 'path': None,
                                      'reason': MISSING_INPUT['goal_metrics']}
        else:
            inputs['goal_metrics'] = {'found': True, 'path': os.path.dirname(goal_files[0]),
                                      'reason': None, 'source': 'goal_metrics'}
            name_col = 'normalization' if 'normalization' in goal.columns else 'layer'
            goal['layer_c'] = goal[name_col].map(canonical_layer)
            goal['hvg_fraction'] = goal['hvg_fraction'].astype(float)
            goal = goal.drop_duplicates(subset=['layer_c', 'hvg_fraction'], keep='last')
            # the step computes the HVG threshold only; rows at another
            # fraction come from an earlier run in the same folder
            if hvg_threshold is not None and \
                    np.isclose(goal['hvg_fraction'], float(hvg_threshold)).any():
                goal = goal[np.isclose(goal['hvg_fraction'], float(hvg_threshold))]
            inputs['goal_metrics']['layers'] = _goal_layer_status(goal)
            for _, r in goal.iterrows():
                frac = float(r['hvg_fraction'])
                if 'spatial_coherence' in goal.columns and pd.notna(r['spatial_coherence']):
                    add('spatial_coherence', r['spatial_coherence'],
                        layer=r['layer_c'], hvg_fraction=frac)
                if 'marker_auroc_mean' in goal.columns and pd.notna(r['marker_auroc_mean']):
                    add('marker_auroc', r['marker_auroc_mean'],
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


def _p_text(p, test):
    """'<test> p = 0.002', or 'p < 0.001' below that; the exact value is in
    decision_summary.csv."""
    if p is None or not np.isfinite(p):
        return f'{test} p not available'
    return f'{test} p &lt; 0.001' if p < 1e-3 else f'{test} p = {p:.3f}'


def _and(items):
    """'a', 'a and b', 'a, b and c'."""
    items = [str(i) for i in items]
    return items[0] if len(items) == 1 else ', '.join(items[:-1]) + ' and ' + items[-1]


def _pct(fraction, digits=0):
    """A fraction as a percentage, '11%'."""
    if fraction is None or not np.isfinite(fraction):
        return 'n/a'
    return f'{100 * fraction:.{digits}f}%'


# Below this shrinkage factor at the median FOV the report says that the bias
# shift of block 1 is a lower bound.
SHRINKAGE_NOTE_BELOW = 0.95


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


def _signed_shift_pct(shift, slope):
    """The fitted change of library size from the first to the last FOV along
    the trend of the FOV random intercepts, in percent of the first FOV: the
    bias shift when the trend rises, -100 shift / (100 + shift) when it falls."""
    if shift is None or slope is None or not (np.isfinite(shift) and np.isfinite(slope)):
        return np.nan
    if slope >= 0:
        return float(shift)
    return -100.0 * float(shift) / (100.0 + float(shift))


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
# The seven blocks. Each returns (rows, figure, parts, status): rows of the
# decision summary, a figure or None, a dict with the finding, recommendation,
# warnings, notes and details as HTML, and 'computed' or 'not computed: <reason>'.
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
            ax.annotate(f'{value:.3g}', (0, value), xytext=(6, 0),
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
    icc_sel = _metric_value(metrics, 'icc_reml', layer=RAW_LAYER)
    icc = float(icc_sel['value'].iloc[0]) if len(icc_sel) else np.nan
    n_fov_text = _fmt(int(n_fov)) if np.isfinite(n_fov) else 'n/a'

    alpha = float(cfg['alpha'])
    effect = np.isfinite(lrt_p) and lrt_p < alpha
    drifts = np.isfinite(drift_p) and drift_p < alpha
    if effect:
        finding = (f'Library size differs between FOVs beyond what the tissue '
                   f'explains: {_pct(icc)} of the remaining variance lies between '
                   f'FOVs ({_p_text(lrt_p, "likelihood-ratio test")}). '
                   if np.isfinite(icc) else
                   f'Library size differs between FOVs beyond what the tissue '
                   f'explains ({_p_text(lrt_p, "likelihood-ratio test")}). ')
    else:
        finding = (f'No evidence that library size differs between FOVs beyond '
                   f'what the tissue explains ({_p_text(lrt_p, "likelihood-ratio test")}). ')
    # the change from the first to the last FOV takes its direction from the
    # slope; the bias shift is the same change in percent of the lower end
    signed = _signed_shift_pct(shift, slope)
    bench = (f' (benchmark median {_fmt(pos["benchmark_median"], 0)}%, range '
             f'{_fmt(pos["benchmark_min"], 0)} to {_fmt(pos["benchmark_max"], 0)}%)'
             if np.isfinite(pos['benchmark_median']) else '')
    if drifts and np.isfinite(signed):
        finding += (f'Along the FOV order, the FOV effect '
                    f'{"lowers" if signed < 0 else "raises"} library size by '
                    f'<b>{_fmt(abs(signed), 0)}%</b> from the first to the last of '
                    f'{n_fov_text} FOVs ({_p_text(drift_p, "drift test")}); bias '
                    f'shift {_fmt(shift, 0)}%{bench}.')
    elif drifts:
        finding += (f'Along the FOV order the bias shift is <b>{_fmt(shift, 0)}%</b> '
                    f'over {n_fov_text} FOVs ({_p_text(drift_p, "drift test")}){bench}.')
    else:
        change = (f'fitted {"fall" if signed < 0 else "rise"} of '
                  f'{_fmt(abs(signed), 0)}% from the first to the last of '
                  f'{n_fov_text} FOVs, ' if np.isfinite(signed) else '')
        finding += (f'No significant drift along the FOV order '
                    f'({_p_text(drift_p, "drift test")}; {change}bias shift '
                    f'{_fmt(shift, 0)}%).')
    warnings = []
    if np.isfinite(shrinkage) and shrinkage < SHRINKAGE_NOTE_BELOW:
        text = (f'The bias shift is a lower bound: the effect of FOVs with few '
                f'cells is shrunk towards zero (shrinkage factor at the median FOV '
                f'{_fmt(shrinkage, 2)}; 1 means none).')
        if shrinkage > 0 and np.isfinite(slope) and np.isfinite(n_fov) and band:
            # the slope divided by the shrinkage factor: the shift without it
            shift_adj = 100.0 * (np.exp((n_fov - 1) * abs(slope) / shrinkage) - 1.0)
            band_adj = _assign_band(shift_adj, drift_p, cfg)
            text += (f' With the slope divided by that factor the shift is about '
                     f'{_fmt(shift_adj, 0)}%, '
                     + (f'which leaves the band {band}.' if band_adj == band else
                        f'which would put it in the {band_adj} band '
                        f'({cfg["bands"][band_adj]["rule"]}).'))
        warnings.append(text)
    details = (
        f'<p>Raw counts. FOV random intercept: variance &tau;<sup>2</sup> = '
        f'{_fmt(tau2, 4)} (95% cluster-bootstrap interval {_fmt(ci[0], 4)} to '
        f'{_fmt(ci[1], 4)}), {_p_text(lrt_p, "likelihood-ratio test")}, '
        f'&Delta;BIC = {_fmt(dbic, 1)} (positive: the model with a FOV effect '
        f'fits better). Drift along the FOV order (the FOVs ranked by their number, '
        f'or by the order the configuration gives): slope {_fmt(slope, 5)} per FOV, '
        f'Pearson r = {_fmt(drift_r, 2)}, {_p_text(drift_p, "drift test")}; '
        f'bias shift {_fmt(shift, 1)}%'
        + (f', higher than on {_fmt(pos["percentile_rank"], 0)}% of the '
           f'benchmark slides' if np.isfinite(pos['percentile_rank']) else '')
        + (f'; shrinkage factor at the median FOV: {_fmt(shrinkage, 3)} (1 means '
           f'no shrinkage of the FOV effects towards zero)'
           if np.isfinite(shrinkage) else '')
        + '.</p>\n')

    # ---- per-FOV quality-control signals, when the run computed them: one
    #      descriptive table under the band, one row per signal in the summary
    signals_path = info.get('signals_path')
    if signals_path:
        signals = pd.read_csv(signals_path)
        for _, r in signals.iterrows():
            rows.append(_row(block, f"signal_drift_r[{r['signal']}]",
                             r.get('drift_pearson_r'), pd.Series(dtype=float),
                             'no band', 'see block 1', version))
        details += _signal_table_html(signals)
    # the model of the raw-counts layer, as fitted
    if info.get('path'):
        try:
            summ = pd.read_csv(info['path'])
            raw = summ[summ['layer'].map(canonical_layer) == RAW_LAYER]
            if len(raw):
                finding += (f' <span class="model">Model: <code>'
                            f'{_esc(model_formulas(raw.iloc[0])[0])}</code></span>')
        except Exception:
            pass
    parts = {'finding': finding, 'band': band, 'band_rule': rule,
             'recommendation': action if band else '', 'warnings': warnings,
             'details': details}
    return rows, fig, parts, 'computed'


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
        column = str(r.get('column', ''))
        if column.startswith('obs column '):
            column = column[len('obs column '):]
        body += (
            '<tr>'
            f"<td style='padding:3px 10px'>{_esc(_signal_label(r['signal']))}</td>"
            f"<td style='padding:3px 10px'><code>{_esc(column)}</code></td>"
            f"<td style='padding:3px 10px'>{_esc(r.get('response_transform', ''))}</td>"
            f"<td style='padding:3px 10px'>{_esc(str(r.get('status', '')).replace('_', ' '))}</td>"
            f"<td style='padding:3px 10px'>{cell(r, 'drift_pearson_r')}</td>"
            f"<td style='padding:3px 10px'>{cell(r, 'drift_p_adjusted', _fmt_p)}</td>"
            f"<td style='padding:3px 10px'>{cell(r, 'drift_slope', lambda v: _fmt(v, 5))}</td>"
            f"<td style='padding:3px 10px'>{cell(r, 'cross_signal_r')}</td>"
            '</tr>\n')
    head = ''.join(f"<th style='text-align:left;padding:3px 10px'>{h}</th>"
                   for h in ('Signal', 'Column', 'Response', 'Status', 'Drift r',
                             'Adjusted p', 'Slope per FOV', 'Cross-signal r'))
    return (
        '<h4>Per-FOV quality-control signals</h4>\n'
        '<p class="caption">Descriptive: no benchmark band for these signals. '
        'Drift r and its Benjamini-Hochberg adjusted p: drift of the signal\'s '
        'FOV effect along the FOV index. Cross-signal r: correlation across '
        'FOVs of that effect with the FOV effect of library size.</p>\n'
        "<table class='plain'>"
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
            ref_hi = [float(_ref_series(ref, 'icc_reml', layer=l).max())
                      for l in resid if len(_ref_series(ref, 'icc_reml', layer=l))]
            upper = np.nanmax(np.concatenate(
                [vals, [num(icc_hi, l) for l in resid], ref_hi, [0.05]]))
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

    finding, warnings, details = '', [], ''
    if lib:
        others = [l for l in lib if l not in reducing and l != RAW_LAYER]
        # a layer whose FOV variance is not significant (likelihood-ratio p of
        # 0.05 or more; a fit at the boundary gives p = 1) has no FOV effect left
        gone = [l for l in reducing
                if np.isfinite(num(lrt_p, l)) and num(lrt_p, l) >= 0.05]
        lower = [l for l in reducing if l not in gone]
        parts_lib = []
        if lower:
            parts_lib.append(f'{_and(lower)} {"reduces" if len(lower) == 1 else "reduce"} '
                             f'the FOV effect on library size compared with raw counts')
        if others and lower:
            parts_lib.append(f'{_and(others)} {"does" if len(others) == 1 else "do"} not')
        elif others:
            parts_lib.insert(0, f'{_and(others)} {"does" if len(others) == 1 else "do"} '
                                f'not reduce the FOV effect on library size compared '
                                f'with raw counts')
        if gone:
            parts_lib.append(f'{_and(gone)} {"has" if len(gone) == 1 else "have"} no '
                             f'significant FOV effect left (likelihood-ratio p of '
                             f'0.05 or more)')
        if parts_lib:
            finding += '; '.join(parts_lib) + '. '
        elif len(lib) == 1:
            finding += 'Raw counts are the only layer whose library size varies. '
    if resid:
        shares = []
        for layer in resid:
            rv = _ref_series(ref, 'icc_reml', layer=layer)
            p_layer = num(lrt_p, layer)
            shares.append(
                f'{layer} {_pct(num(icc, layer))}'
                + (' (not significant)' if np.isfinite(p_layer) and p_layer >= 0.05 else '')
                + (f', benchmark median {_pct(float(np.median(rv)))} (range '
                   f'{_pct(float(rv.min()))} to {_pct(float(rv.max()))})' if len(rv) else ''))
        finding += (f'In the layers of residuals, which have no library size, the '
                    f'FOVs hold this share of the variance: {"; ".join(shares)}. ')
        items = []
        for layer in resid:
            share, lo, hi = num(icc, layer), num(icc_lo, layer), num(icc_hi, layer)
            interval = (f' (95% bootstrap interval {_fmt(lo, 3)} to {_fmt(hi, 3)})'
                        if np.isfinite(lo) and np.isfinite(hi) else '')
            items.append(
                f'<li><b>{layer}</b>: FOV variance share {_fmt(share, 3)}'
                f'{interval}, {_p_text(num(lrt_p, layer), "likelihood-ratio test")}, '
                f'&Delta;BIC = {_fmt(num(dbic, layer), 1)}</li>')
        details += (
            f'<p>The Pearson-residual layers are modelled on the per-cell mean '
            f'residual; their FOV effect is the share of its variance, after '
            f'tissue, that lies between FOVs, and their &Delta;BIC is not '
            f'compared with that of the raw counts.</p>\n<ul>\n'
            + '\n'.join(items) + '\n</ul>\n')
    if constant:
        finding += (f'{_and(constant)} give every cell the same total, so they '
                    f'have no FOV effect on library size to measure.')
        if caveat:
            warnings.append(caveat)
        details += f'<p class="caption">{no_variability_sentence(constant)}</p>\n'
    if failed:
        warnings.append(f'Not fitted: {listing(failed)} (the batch-effect model '
                        f'failed; the error is in fit_status of the model table).')
    if not_converged:
        warnings.append(f'The optimizer did not converge for '
                        f'{listing(not_converged)}: read the statistics of these '
                        f'layers with care.')
    if drew_ref:
        details += ('<p class="caption">Black tick: benchmark median of the layer; '
                    'grey line: benchmark range. &Delta;BIC grows with the number '
                    'of cells, so the benchmark gives its order of magnitude, not '
                    'a threshold.</p>\n')
    parts = {'finding': finding.strip(), 'recommendation': '',
             'warnings': warnings, 'details': details}
    return rows, fig, parts, 'computed'


def _transformation_family(transformation):
    t = str(transformation)
    if t == 'raw':
        return 'no transformation'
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

    def comparable(layer, transformation):
        # under these the binned CV rests on a small minority of the genes
        small = re.match(r'^log\(x\+0?\.\d+\)$', str(transformation)) is not None
        return not small and canonical_layer(layer) != 'spanorm.pearson'

    def family_values(keep):
        values, layers = {}, {}
        for transformation in col_order:
            col = pivot[transformation].dropna()
            col = col[[keep(layer, transformation) for layer in col.index]]
            if len(col):
                k = _transformation_family(transformation)
                values.setdefault(k, []).extend(col.tolist())
                layers.setdefault(k, []).extend(col.index.tolist())
        return values, layers

    # the family that stabilizes this dataset: lowest median binned CV over
    # the comparable combinations of normalization and transformation, or
    # over all combinations when none is comparable
    fam, fam_layers = family_values(comparable)
    scope = 'the combinations whose CV uses most of the genes'
    if not fam:
        fam, fam_layers = family_values(lambda layer, transformation: True)
        scope = 'all combinations'
    fam_med = {k: float(np.median(v)) for k, v in fam.items()}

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
        ax.set_xticklabels([TRANSFORM_DISPLAY.get(c, c) for c in col_order],
                           rotation=45, ha='right', fontsize=7)
        ax.set_yticks(range(len(row_order)))
        ax.set_yticklabels(row_order, fontsize=7)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                v = mat.to_numpy()[i, j]
                if np.isfinite(v):
                    ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=6)
        ax.set_title(f'Binned CV of variance: {title}', fontsize=10)
    fig.colorbar(im, ax=axes, shrink=0.8, label='binned CV (lower = more stable)')

    ranked = sorted(fam_med.items(), key=lambda kv: kv[1])

    def fam_text(k, v):
        n_comb, n_norm = len(fam[k]), len(set(fam_layers[k]))
        if n_comb == 1:
            only = fam_layers[k][0]
            where = 'on raw counts only' if only == RAW_LAYER else f'on {only} only'
        elif n_comb == n_norm:
            where = f'median over {n_norm} normalizations'
        else:
            where = f'median over {n_comb} combinations of {n_norm} normalizations'
        return f'{k} {_fmt(v, 2)} ({where})'
    finding = (f'Binned CV of each transformation over {scope} (lower: the '
               f'variance depends less on the mean): '
               f'{"; ".join(fam_text(k, v) for k, v in ranked)}.')

    best_cmp = {}
    for layer in row_order:
        series = pivot.loc[layer].dropna()
        series = series[[comparable(layer, tr) for tr in series.index]]
        if len(series):
            best_cmp[layer] = series.idxmin()
    details = (
        f'<p>Lowest binned CV per normalization, among the combinations whose CV '
        f'uses most of the genes: '
        f'{"; ".join(f"{k}: {TRANSFORM_DISPLAY.get(v, v)}" for k, v in best_cmp.items())}. '
        f'The decision table marks the lowest value of each normalization over '
        f'all combinations, pseudocounts below 1 included.</p>\n')
    run_layers = set(_metric_value(metrics, 'response_class')['layer'].dropna())
    missing_layers = [l for l in NORM_ORDER if l in run_layers and l not in pivot.index]
    notes = ([f'No binned CV for {_and(missing_layers)}: the transformation analysis '
              f'wrote no value for {"this layer" if len(missing_layers) == 1 else "these layers"}.']
             if missing_layers else [])
    warnings = ['The binned CV of a combination uses only the genes with a '
                'positive mean and variance under it. Under log(x+c) with c '
                'below 1 and for spanorm.pearson these can be a small minority '
                'of the genes, so those values are not comparable with the others.']
    parts = {'finding': finding, 'recommendation': text, 'warnings': warnings,
             'notes': notes, 'details': details}
    return rows, fig, parts, 'computed'


def _block_goals(metrics, inputs, ref, version, bands):
    block = BLOCK_NAMES[3]
    goals = bands['normalization_by_goal']
    rows, panels, texts, missing, recs = [], [], [], [], []
    notes, warnings, provenance = [], [], []
    # not every benchmark slide has every metric (the HVG benchmark leaves
    # marker AUROC empty on some slides), so each goal states how many slides
    # its benchmark values come from
    n_ref_total = int(ref['dataset'].nunique()) if ref is not None else 0
    nmi, nmi_setting = _niche_fov_nmi(metrics, inputs, bands)
    for key, g in goals.items():
        metric = g['metric']
        higher = bool(g.get('higher_is_better', True))
        group = 'pathway' if metric == 'pathway_neutrality' else 'goal_metrics'
        info = inputs.get(group, {'found': False, 'reason': 'no input'})
        sel = _metric_value(metrics, metric).dropna(subset=['value'])
        if not info['found'] or sel.empty:
            errors = sorted({e for e in (info.get('layers') or {}).values() if e})
            reason = info.get('reason') or (
                f'no {g["metric_label"]} in the checkpoints ({errors[0]})' if errors
                else GOAL_METRIC_MISSING.get(metric, f'no {metric} values'))
            missing.append((g['label'], g['metric_label'], reason))
            rows += [dict(r, quantity=f'{metric}[all]') for r in
                     _not_computed(block, f'{g["label"]}: {reason}', version)]
            continue
        # one value per method: the value at the one HVG fraction of the rows
        # (the goal-metrics step computes the HVG threshold only), or the
        # median over the HVG fractions of the rows
        per_method = sel.groupby('layer')['value'].median()
        fracs = sorted(set(sel['hvg_fraction'].dropna().astype(float)))
        if len(fracs) == 1:
            at, at_short = (f'at the HVG fraction {_pct(fracs[0])}',
                            f'{_pct(fracs[0])} HVGs')
        elif fracs:
            at, at_short = (f'the median over the HVG fractions {_percent_list(fracs)}',
                            f'median over {_percent_list(fracs)} HVGs')
        else:
            at, at_short = 'the median over the HVG fractions of the run', ''
        source = ('the pathway analysis' if group == 'pathway' else
                  'the goal-metrics step' if info.get('source') == 'goal_metrics'
                  else 'the HVG benchmark')
        layer_status = info.get('layers') or {}
        absent = [l for l in layer_status if l not in per_method.index]
        if absent:
            errors = sorted({layer_status[l] for l in absent if layer_status[l]})
            notes.append(f'{g["label"]}: no {g["metric_label"]} for {_and(absent)}'
                         + (f' ({"; ".join(errors)})' if errors else '')
                         + f'; the ranking covers {len(per_method)} of '
                           f'{len(per_method) + len(absent)} layers.')
        ref_per_method = {}
        for layer in per_method.index:
            rv = _ref_series(ref, metric, layer=layer,
                             hvg_fraction=fracs if fracs else None)
            ref_per_method[layer] = rv
        ref_med = pd.Series({l: (float(np.median(v)) if len(v) else np.nan)
                             for l, v in ref_per_method.items()})
        n_ref_goal = len(_ref_series(ref, metric,
                                     hvg_fraction=fracs if fracs else None))
        provenance.append((g['metric_label'], at, source, n_ref_goal))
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
        firsts = [l for l in order.index if ranks[l] == 1]
        top = ', '.join(firsts)
        ref_top = ', '.join(l for l in ref_order.index if ref_ranks[l] == 1) \
            if len(ref_order) else None
        texts.append(
            f'<li><b>{g["label"]}</b> ({g["metric_label"]}, '
            f'{"higher" if higher else "lower"} is better): <b>{top}</b> first on this '
            f'dataset ({_fmt(float(order.iloc[0]), 2)})'
            + (f', <b>{ref_top}</b> first on the benchmark slides (median '
               f'{_fmt(float(ref_order.iloc[0]), 2)})' if ref_top else '')
            + '.</li>')
        if metric == 'spatial_coherence':
            cautions = _niche_fov_caution(nmi, nmi_setting, firsts,
                                          'ranks first for spatial coherence')
            warnings += cautions
            note = _niche_fov_check(nmi, bands.get('caveat', {}).get('highlight_layer'))
            if note and not cautions:
                notes.append(note)
        recs.append(f'<b>{g["label"]}</b>: {g["recommended_label"]}. {g["text"]}')
        panels.append((g['label'], g['metric_label'], higher, order, ref_med, ranks,
                       at_short))

    if not panels:
        reason = '; '.join(f'{lbl}: {rsn}' for lbl, _, rsn in missing)
        return rows, None, {'missing': missing}, f'not computed: {reason}'

    # ---- figure: one ranked dot plot per goal
    fig, axes = plt.subplots(1, len(panels), figsize=(4.6 * len(panels), 4.8))
    for ax, (label, metric_label, higher, order, ref_med, ranks, at_short) in \
            zip(np.atleast_1d(axes), panels):
        y = np.arange(len(order))
        ax.scatter(order.to_numpy(), y, s=55, color=DATASET_COLOR,
                   edgecolors='black', linewidths=0.5, zorder=4,
                   label='this dataset')
        rvals = ref_med.reindex(order.index).to_numpy(dtype=float)
        if np.isfinite(rvals).any():
            ax.scatter(rvals, y, s=55, facecolors='none',
                       edgecolors=BENCHMARK_COLOR, linewidths=1.2, zorder=3,
                       label='benchmark median (same HVG fractions)')
        ax.set_yticks(y)
        ax.set_yticklabels([f'{ranks[l]}. {l}' for l in order.index], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel(f'{metric_label}' + (f', {at_short}' if at_short else '')
                      + f' ({"higher" if higher else "lower"} is better)', fontsize=8)
        ax.set_title(label, fontsize=10, fontweight='bold')
        ax.grid(axis='x', linewidth=0.3, alpha=0.5)
    handles, labels = np.atleast_1d(axes)[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=2, fontsize=8,
               frameon=False, bbox_to_anchor=(0.5, -0.03))
    plt.tight_layout()

    # ---- where the values come from, one sentence per source
    sources = {}
    for metric_label, at, source, _ in provenance:
        sources.setdefault((at, source), []).append(metric_label)
    details = ('<p>One value per method: '
               + '; '.join(f'{_and(labels)} {at}, from {source}'
                           for (at, source), labels in sources.items()) + '.')
    if n_ref_total:
        details += (' Benchmark values at the same HVG fractions, from '
                    + '; '.join(f'{n} of {n_ref_total} slides for {metric_label}'
                                for metric_label, _, _, n in provenance) + '.')
    details += '</p>\n'
    finding = '<ul>\n' + '\n'.join(texts) + '\n</ul>\n'
    parts = {'finding': finding, 'recommendation': ' '.join(recs),
             'warnings': warnings, 'notes': notes, 'missing': missing,
             'details': details}
    status = 'computed' if not missing else \
        'computed in part: ' + '; '.join(f'{lbl} not computed ({rsn})'
                                         for lbl, _, rsn in missing)
    return rows, fig, parts, status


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

    # share of layers whose HVG stability exceeds every random draw, and the
    # mean of the draws: read the random values back from the checkpoints
    above, over_mean, n_draws = {}, {}, set()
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
                    finite = [float(x) for x in rand
                              if x is not None and np.isfinite(float(x))]
                    if finite:
                        n_draws.add(len(finite))
                        k, n = over_mean.get(frac, (0, 0))
                        over_mean[frac] = (k + int(float(r['hvg_stability'])
                                                   > np.mean(finite)), n + 1)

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

    # a layer counts as more stable than the random sets when its HVG
    # stability is above every random draw (a tie, as at ARI 1.0, is not)
    draws = n_draws.pop() if len(n_draws) == 1 else None
    sets = f'all {draws} random gene sets' if draws else 'every random gene set'
    counts, counts_mean = [], []
    for frac in fracs:
        k, n = above.get(frac, (None, None))
        if n:
            counts.append(f'{frac:.0%}: {k} of {n}')
        k, n = over_mean.get(frac, (None, None))
        if n:
            counts_mean.append(f'{frac:.0%}: {k} of {n}')
    helps = [frac for frac in fracs if above.get(frac, (0, 0))[1]
             and above[frac][0] > above[frac][1] / 2]
    tested = [f for f in fracs if above.get(f, (0, 0))[1]]
    if helps and len(helps) == len(tested):
        verdict = (f'HVG sets give more stable clusters than {sets} of the same '
                   f'size in most layers at '
                   + ('the only fraction tested, ' if len(tested) == 1 else 'every fraction tested, ')
                   + _and(f'{f:.0%}' for f in helps))
    elif helps:
        verdict = (f'HVG sets give more stable clusters than {sets} of the same '
                   f'size in most layers only at '
                   + _and(f'{f:.0%}' for f in helps))
    else:
        verdict = (f'In most layers, the HVG set does not give more stable clusters '
                   f'than {sets} of the same size at any fraction tested')
    gains = []
    for frac in fracs:
        rv = _ref_series(ref, 'delta_ari_hvg_random', hvg_fraction=frac)
        gain = f'{frac:.0%}: median gain {_fmt(float(per_frac[frac]), 2)}'
        if len(rv):
            pos_f = _position(float(per_frac[frac]), rv)
            gain += f', benchmark median {_fmt(pos_f["benchmark_median"], 2)}'
        gains.append(gain)
    finding = (verdict + (f' (layers more stable than {sets}: {"; ".join(counts)})'
                          if counts else '') + '.'
               + (f' Gain in cluster stability (ARI) over the mean of the random '
                  f'sets: {"; ".join(gains)}.' if gains else ''))
    details = (f'<p>Layers more stable than the mean of the random sets: '
               f'{"; ".join(counts_mean)}.</p>\n' if counts_mean else '')
    parts = {'finding': finding, 'recommendation': cfg['text'],
             'warnings': ['The gain measures how stable the clusters are, not whether '
                          'they are right.'],
             'details': details}
    return rows, fig, parts, 'computed'


def _block_caveat(metrics, inputs, ref, version, bands):
    block = BLOCK_NAMES[5]
    fixed = bands['caveat']['text']
    info = inputs.get('annotation_agreement', {'found': False, 'reason': 'no input'})
    sel = _metric_value(metrics, 'mean_ari_vs_others').dropna(subset=['value'])
    if not info['found'] or sel.empty:
        reason = info.get('reason') or 'no annotation agreement matrix'
        rows = _not_computed(block, reason, version)
        parts = {'finding': '', 'recommendation': '', 'warnings': [fixed],
                 'details': ''}
        return rows, None, parts, f'not computed: {reason} (the caveat holds regardless)'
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

    divergent = [l for l in layers if float(per[l]) < divergent_thr]
    frac = ari_fraction(info.get('path'))
    finding = ((f'At the HVG fraction {frac:.0%} (the HVG threshold of the run), '
                f'the cell types' if frac is not None else 'The cell types')
               + f' annotated after <b>{focus}</b> agree with those of '
               f'the other methods at a mean ARI of <b>{_fmt(focus_v, 2)}</b>, '
               f'against {_fmt(among, 2)} among the other methods.')
    if divergent:
        finding += (f' Below the divergence threshold (mean ARI '
                    f'{divergent_thr:g}): {", ".join(divergent)}.')
    # the first sentence of the cross-method caveat names the method; the
    # rest of it says what the fixed caveat says
    cross = bands.get('cross_method_caveat', {}).get('text', '').split('. ')[0].rstrip('.')
    most_divergent = min(layers, key=lambda l: float(per[l])) if layers else None
    warnings = [fixed]
    recommendation = f'{cross}.' if cross and focus == most_divergent else ''
    details = (f'<p class="caption">Bars: mean ARI of each method against the other '
               f'methods; black tick: benchmark median; dotted line: divergence '
               f'threshold {divergent_thr:g}.</p>\n')
    parts = {'finding': finding, 'recommendation': recommendation,
             'warnings': warnings, 'details': details}
    return rows, fig, parts, 'computed'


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


def niche_setting(settings, cfg):
    """The setting of the niche grid that block 7 and the niche maps show: the
    default setting of decision_bands.json when the grid holds it, otherwise the
    last setting in (lambda, resolution) order; None without settings."""
    settings = sorted(settings or [])
    if not settings:
        return None
    default = (float(cfg['default_setting']['lambda']),
               float(cfg['default_setting']['resolution']))
    return default if default in settings else settings[-1]


def _niche_fov_nmi(metrics, inputs, bands):
    """The NMI between niche and FOV within regions of each layer at the setting
    block 7 shows, and that setting; (None, None) without two layers with a
    value."""
    info = inputs.get('niche', {})
    setting = niche_setting(info.get('settings'), bands['spatial_niches']) \
        if info.get('found') else None
    if setting is None:
        return None, None
    tag = f'[l{setting[0]},r{setting[1]}]'
    sel = metrics[metrics['metric'] == 'niche_nmi_fov_region' + tag].dropna(subset=['value'])
    values = sel.groupby('layer')['value'].first()
    return (values, setting) if len(values) >= 2 else (None, None)


def _niche_fov_caution(nmi, setting, layers, what, why=''):
    """A caution for each layer among `layers` whose niches have a higher NMI
    between niche and FOV within regions than those of every other layer."""
    if nmi is None:
        return []
    out = []
    for layer in layers:
        others = nmi.drop(layer, errors='ignore')
        if layer not in nmi.index or not len(others) or nmi[layer] <= others.max():
            continue
        out.append(f'{layer} {what}, and its niches follow the FOVs more than those '
                   f'of any other layer: NMI between niche and FOV within regions '
                   f'{_fmt(float(nmi[layer]), 3)}, against {_fmt(float(others.min()), 3)} '
                   f'to {_fmt(float(others.max()), 3)} for the other layers (lambda '
                   f'{setting[0]:g}, resolution {setting[1]:g}; '
                   f'<a href="#niches">niche maps</a>). {why}Part of this result may '
                   f'come from the FOVs rather than from the tissue.')
    return out


def _niche_fov_check(nmi, layer):
    """Where the niches of `layer` stand among the layers in NMI between niche
    and FOV within regions, as a sentence, or ''."""
    if nmi is None or layer not in nmi.index:
        return ''
    others = nmi.drop(layer)
    rank = int(nmi.rank(method='min')[layer])
    section = [a for a, _ in REPORT_SECTIONS].index('niches') + 1
    return (f'Niches of {layer} and the FOVs on this dataset: NMI between niche and '
            f'FOV within regions {_fmt(float(nmi[layer]), 3)}, rank {rank} of '
            f'{len(nmi)} from the lowest (the other layers {_fmt(float(others.min()), 3)} '
            f'to {_fmt(float(others.max()), 3)}; section {section}).')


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
    setting = niche_setting(settings, cfg)
    tag = f'[l{setting[0]},r{setting[1]}]'
    setting_text = f'lambda {setting[0]:g}, resolution {setting[1]:g}'

    rows, panels, texts, chaos_firsts = [], [], [], []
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
            last = ', '.join(l for l in order.index if order[l] == order.iloc[-1])
            low, high = ('lowest', 'highest') if ascending else ('highest', 'lowest')
            if order.iloc[0] == order.iloc[-1]:
                ends = f'{_fmt(float(order.iloc[0]), 3)} on all {len(order)} normalizations'
            else:
                ends = (f'{low} <b>{first}</b> ({_fmt(float(order.iloc[0]), 3)}), {high} '
                        f'<b>{last}</b> ({_fmt(float(order.iloc[-1]), 3)}) over '
                        f'{len(order)} normalizations; '
                        f'{"lower" if ascending else "higher"} ranks first')
            texts.append(
                f'<li><b>{label}</b> <span class="tag tag-{evidence}">{evidence}</span>: '
                f'{ends}.</li>')
            if metric == 'niche_chaos':
                chaos_firsts = [l for l in order.index if ranks[l] == 1]
            ref_med = pd.Series({l: (float(np.median(v)) if len(v) else np.nan)
                                 for l, v in ref_values.items()})
            panels.append((label, ascending, order, ref_med, ranks))
        else:
            texts.append(
                f'<li><b>{label}</b> <span class="tag tag-{evidence}">{evidence}</span>: '
                f'{int(values.min())} to {int(values.max())} over {len(order)} '
                f'normalizations.</li>')
    if not rows:
        reason = f'the niche summaries hold no value at {setting_text}'
        return _not_computed(block, reason, version), None, {}, f'not computed: {reason}'

    # ---- figure: one ranked dot plot per diagnostic, and the number of
    #      niches of every layer across the settings of the grid, in rows of at
    #      most three panels
    counts = metrics[metrics['metric'].str.startswith('n_niches[')].dropna(subset=['value'])
    n_axes = len(panels) + 1
    nrows = int(np.ceil(n_axes / 3))
    ncols = int(np.ceil(n_axes / nrows))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.0 * ncols, 4.4 * nrows),
                             squeeze=False)
    axes = axes.ravel()
    for ax in axes[n_axes:]:
        ax.remove()
    axes = axes[:n_axes]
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
    ax.legend(fontsize=7, frameon=False, loc='upper left', bbox_to_anchor=(1.02, 1.0))
    handles, labels = axes[0].get_legend_handles_labels()
    if panels and handles:
        fig.legend(handles, labels, loc='upper center', ncol=2, fontsize=8,
                   frameon=False, bbox_to_anchor=(0.5, 0.0))
    plt.tight_layout()

    layers_here = set(metrics.loc[metrics['metric'].str.endswith(tag), 'layer'].dropna())
    run_layers = set(_metric_value(metrics, 'response_class')['layer'].dropna())
    absent = [l for l in NORM_ORDER if l in run_layers and l not in layers_here]
    if absent:
        on = f'{len(layers_here)} of {len(layers_here) + len(absent)} layers'
    elif run_layers:
        on = 'every layer'
    else:
        on = f'{len(layers_here)} layer{"" if len(layers_here) == 1 else "s"}'
    finding = (f'<p>Niches identified with BANKSY on {on}, at {setting_text} '
               f'(one of the {len(settings)} settings of the grid):</p>\n<ul>\n'
               + '\n'.join(texts) + '\n</ul>\n')
    details = (f'<p>{cfg["text"]}</p>\n'
               '<p class="caption">The enrichment rows measure agreement with the '
               'region annotations supplied with the dataset (external); the '
               'continuity, the agreement between normalizations, the FOV rows '
               'and the number of niches measure internal consistency.</p>\n')
    notes = []
    if absent:
        notes.append(f'No niche summary for {_and(absent)} at {setting_text}.')
    if info.get('regions_note'):
        notes.append(f'Enrichment rows not computed: {info["regions_note"]}.')
    nmi, _ = _niche_fov_nmi(metrics, inputs, bands)
    warnings = _niche_fov_caution(
        nmi, setting, chaos_firsts, 'has the most continuous niches (lowest CHAOS)',
        why='FOVs are contiguous tiles, so niches that follow them are continuous. ')
    parts = {'finding': finding, 'recommendation': cfg.get('action', ''),
             'warnings': warnings, 'notes': notes, 'details': details,
             'setting': setting}
    return rows, fig, parts, 'computed'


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
            rows, fig, parts, status = fn(metrics, inputs, ref, version, bands)
        except Exception as exc:
            reason = f'failed: {type(exc).__name__}: {exc}'
            rows, fig, parts, status = _not_computed(name, reason, version), None, {}, \
                f'not computed ({reason})'
        table_rows.extend(rows)
        parts = dict(parts) if isinstance(parts, dict) else {}
        for key, empty in (('finding', ''), ('recommendation', ''), ('warnings', []),
                           ('notes', []), ('details', ''), ('band', None),
                           ('band_rule', ''), ('missing', [])):
            parts.setdefault(key, empty)
        # details, notes and warnings of the block as one piece of HTML
        html = parts['details'] + ''.join(
            f'<p>{text}</p>\n' for text in parts['notes'] + parts['warnings'])
        blocks.append(dict(parts, name=name, status=status, figure=fig, html=html))
    table = pd.DataFrame(table_rows, columns=SUMMARY_COLUMNS)
    n_ref = int(ref['dataset'].nunique()) if ref is not None else 0
    return {'table': table, 'blocks': blocks, 'reference_version': version,
            'metrics': metrics, 'inputs': inputs, 'notes': notes,
            'reference_path': reference_path, 'n_reference_slides': n_ref}


# How each block of the decision summary appears in the report. The title of
# a card links to the subsection that shows the block's figure (BLOCK_ANCHOR)
# when the block was computed, and to its section (BLOCK_DISPLAY) when it was
# not: that section says why.
BLOCK_ANCHOR = {
    '1 FOV drift': 'fov-drift',
    '2 Residual FOV effect by normalization': 'fov-layers',
    '3 Variance stabilization': 'variance',
    '4 Normalization by goal': 'goals',
    '5 HVG threshold': 'hvg',
    '6 Caveat': 'celltypes-agreement',
    '7 Spatial niches': 'niches',
}
BLOCK_DISPLAY = {
    '1 FOV drift': ('FOV drift', 'fov'),
    '2 Residual FOV effect by normalization': ('FOV effect by normalization layer', 'fov'),
    '3 Variance stabilization': ('Variance stabilization', 'variance'),
    '4 Normalization by goal': ('Normalization by analysis goal', 'goals'),
    '5 HVG threshold': ('HVG selection', 'hvg'),
    '6 Caveat': ('Agreement between normalizations', 'celltypes'),
    '7 Spatial niches': ('Spatial niches', 'niches'),
}
# Blocks whose recommendation is a row of Supplementary Table 1.
RECOMMENDATION_FROM_TABLE = {'1 FOV drift', '3 Variance stabilization',
                             '4 Normalization by goal', '5 HVG threshold', '6 Caveat'}
# The sections of the report, in order: anchor and title. The contents box
# and the headings are built from this list; the last one is not numbered.
# The titles are also the keys of report_sections in stages_computed.json.
REPORT_SECTIONS = [
    ('summary', 'Decision summary'),
    ('overview', 'Dataset overview'),
    ('fov', 'FOV batch effect'),
    ('variance', 'Variance stabilization'),
    ('hvg', 'HVG selection'),
    ('goals', 'Normalization by analysis goal'),
    ('celltypes', 'Cell typing'),
    ('niches', 'Spatial niches'),
    ('glossary', 'Abbreviations and terms'),
]
# The section that shows the results of each stage.
SECTION_TITLES = dict(REPORT_SECTIONS)
STAGE_SECTION = {'batch_effect': 'fov', 'transformation': 'variance',
                 'hvg_benchmark': 'hvg', 'goal_metrics': 'goals',
                 'annotation': 'celltypes', 'annotation_agreement': 'celltypes',
                 'pathway': 'goals', 'niche': 'niches'}
GLOSSARY = [
    ('BISTRO', 'Bias Identification in Spatial TRanscriptOmics, the pipeline '
               'that wrote this report'),
    ('FOV', 'field of view, one imaged tile of the slide'),
    ('HVG', 'highly variable genes'),
    ('MELM', 'mixed-effects linear model: the fixed effect set by the '
             'configuration (fixed_effect_column, by default the tissue '
             'category) and a random intercept per FOV, nested in the groups of '
             'vc_column when that is set (Model, section 3)'),
    ('Normalization layers', 'none: raw counts, not normalized; cpm, cp10k, '
                             'cp100: counts per million, per ten thousand and per '
                             'hundred, each cell scaled to that total; scran: '
                             'pooled size factors; deseq2: median-of-ratios size '
                             'factors; tmm: trimmed mean of M-values size factors; '
                             'areaNorm: counts divided by the cell area over the '
                             'median area; scTransform: Pearson residuals of a '
                             'regularized negative binomial model; spanorm.logpac '
                             'and spanorm.pearson: SpaNorm, a spatially aware '
                             'normalization, with log percentile-adjusted counts '
                             'or Pearson residuals (Supplementary Table 1 writes '
                             'SpaNorm-logpac and SpaNorm-pearson)'),
    ('Library size', 'total counts of a cell'),
    ('Bias shift', '100 &times; (exp((N &minus; 1) &times; |slope|) &minus; 1), '
                   'with slope the slope of the per-FOV random intercepts (log '
                   'library size) on the FOV rank and N the number of FOVs: the '
                   'fitted difference in library size between the two ends of '
                   'the FOV order, in percent of the lower end, whether library '
                   'size rises or falls along the order (Supplementary Table 1)'),
    ('LRT', 'likelihood-ratio test of the FOV random intercept'),
    ('Benjamini-Hochberg', 'correction of p-values for the number of tests; the '
                           'corrected value is called q (column lrt_qvalue) or '
                           'adjusted p (table of the per-FOV signals)'),
    ('SD', 'standard deviation'),
    ('BIC, &Delta;BIC', 'Bayesian information criterion; &Delta;BIC is the BIC '
                        'of the model without a FOV effect minus that of the '
                        'model with one (positive: the FOV effect is supported)'),
    ('&tau;<sup>2</sup>, REML', 'variance of the FOV random intercept, '
                                'estimated by restricted maximum likelihood'),
    ('FOV variance share', 'share of the variance left after tissue that lies '
                           'between FOVs, &tau;<sup>2</sup> / (&tau;<sup>2</sup> + '
                           '&sigma;<sup>2</sup>); with vc_column set, '
                           '&tau;<sup>2</sup> / (&tau;<sup>2</sup> + '
                           '&tau;<sup>2</sup><sub>vc</sub> + &sigma;<sup>2</sup>), '
                           '&tau;<sup>2</sup><sub>vc</sub> being the variance '
                           'between the groups of that column'),
    ('CV', 'coefficient of variation'),
    ('Transformations', 'log(x + c) for each pseudocount c of the run (the log '
                        'family); acosh, (1/&radic;&alpha;) acosh(2&alpha;x + 1) '
                        'with &alpha; = 0.05; square root; Pearson residuals of a '
                        'negative binomial fit, on raw counts only; no '
                        'transformation'),
    ('Binned CV', 'the genes with a positive mean and variance, sorted by mean '
                  'expression into 20 bins holding the same number of genes; the '
                  'coefficient of variation, across bins, of the median gene '
                  'variance per bin after transformation. Lower means the '
                  'variance depends less on the mean'),
    ('PC1', 'first principal component'),
    ('ARI', 'adjusted Rand index: agreement of two partitions, 1 for identical'),
    ('Clustering stability', 'median ARI between the Leiden clusterings of pairs '
                             'of bootstrap subsamples of the cells, on the cells '
                             'each pair shares; 1 means the same clusters every '
                             'time'),
    ('HVG gain', 'clustering stability with the HVG set minus the mean over '
                 'random gene sets of the same size; a layer counts as more '
                 'stable than the random sets only when its HVG stability is '
                 'above every random draw'),
    ('AUROC', 'area under the receiver operating characteristic curve'),
    ('Spatial coherence', 'on a random subsample of the cells (hvg_subsample_frac, '
                          '80% in the sample configurations), the Leiden clusters '
                          'of the layer on its HVGs; the share of the k nearest '
                          'spatial neighbours of a cell among those cells '
                          '(hvg_k_neighbors, 15 in the sample configurations) that '
                          'fall in its own cluster, averaged over cells'),
    ('Marker AUROC', 'on the same cells and HVGs, the five top marker genes of '
                     'each reference cell type in this layer (Wilcoxon rank-sum '
                     'test) and the AUROC with which each separates that type '
                     'from the other cells, averaged over genes and types. The '
                     'reference cell types are the InSituType labels of the raw '
                     'counts (none) at 100% HVGs, or the labels of '
                     'referenceAnnotation when that is set'),
    ('Hallmark gene sets', 'the gene sets of the Hallmark collection of MSigDB '
                           '(Molecular Signatures Database)'),
    ('Flagged gene set', 'a Hallmark gene set whose share retained by the HVGs of '
                         'a method lies more than 1.5 standard deviations from '
                         'the mean over the methods (|z| &gt; 1.5); the '
                         'exploratory-baseline score of a method is its share of '
                         'flagged sets, at the HVG fractions below 100%'),
    ('InSituType', 'cell typing method that assigns each cell to the closest '
                   'cell type of a reference profile'),
    ('BANKSY', 'clustering that combines the expression of a cell with that of '
               'its neighbours to find spatial niches; lambda weights the '
               'neighbours and resolution sets how many niches are found'),
    ('CHAOS', 'spatial continuity of a partition: on coordinates scaled per '
              'axis, the mean distance from each cell to the nearest cell with '
              'the same label (lower: more continuous)'),
    ('NMI', 'normalized mutual information'),
    ('Percentile rank', 'share of the benchmark slides whose value lies below '
                        'this dataset (decision_summary.csv)'),
    ('statistical, internal, external',
     'what a finding rests on: the data themselves; the consistency of a '
     'pipeline or the agreement between pipelines; agreement with region '
     'annotations supplied with the dataset, the only evidence about '
     'biological correctness'),
]


def _heading(anchor):
    titles = dict(REPORT_SECTIONS)
    number = [a for a, _ in REPORT_SECTIONS].index(anchor) + 1
    prefix = '' if anchor == REPORT_SECTIONS[-1][0] else f'{number}. '
    return f'<h2 id="{anchor}">{prefix}{titles[anchor]}</h2>\n'


def _section_link(anchor):
    titles = dict(REPORT_SECTIONS)
    number = [a for a, _ in REPORT_SECTIONS].index(anchor) + 1
    return f'<a href="#{anchor}">{number}. {titles[anchor]}</a>'


def _esc(text):
    """Text that comes from data or messages, made safe for the HTML."""
    import html as _html
    return _html.escape(str(text), quote=False)


_SKIP_REASON = re.compile(r'^skipped by configuration \((\w+) = true\)$')
# The end of the status of block 6 when its caveat is shown without values.
CAVEAT_HOLDS = ' (the caveat holds regardless)'


def _one_reason(reason):
    """One reason for the reader: switched off by the configuration, failed,
    no output found (the file pattern in small print), or the reason itself."""
    reason = str(reason).strip()
    m = _SKIP_REASON.match(reason)
    if m:
        return f'switched off in the configuration (<code>{m.group(1)} = true</code>)'
    if reason.startswith('failed:'):
        return (f'the report could not compute it <span class="detail">'
                f'{_esc(reason[len("failed:"):].strip())}</span>')
    if reason.startswith('no ') and re.search(r'\*|\.csv\b|\.tsv\b', reason):
        return f'no output of this stage was found; <span class="detail">{_esc(reason)}</span>'
    head, sep, tail = reason.partition(': ')
    if sep and tail.startswith('no '):
        return f'{_esc(head)}; <span class="detail">{_esc(tail)}</span>'
    return _esc(reason)


def _reason_text(reason):
    """A stage or block reason for the reader. A reason of several parts
    ('Label: reason; Label: reason') is written part by part; the end
    CAVEAT_HOLDS is left out, because the caller shows the caveat itself."""
    reason = str(reason)
    if reason.endswith(CAVEAT_HOLDS):
        reason = reason[:-len(CAVEAT_HOLDS)]
    if reason.startswith('failed:') or _SKIP_REASON.match(reason):
        return _one_reason(reason)
    parts = reason.split('; ')
    if len(parts) == 1:
        return _one_reason(reason)
    out = []
    for part in parts:
        m = re.match(r'^([A-Z][^:()\[\]]*): (.+)$', part)
        out.append(f'{_esc(m.group(1))}: {_one_reason(m.group(2))}' if m
                   else _one_reason(part))
    return '; '.join(out)


def _box(kind, text, label=''):
    """A recommendation ('rec'), caution ('warn') or note ('note') box."""
    label = f'<b>{label}</b> ' if label else ''
    return f'<div class="box {kind}">{label}{text}</div>\n'


def _img(fig, alt=''):
    return f'<img src="data:image/png;base64,{fig_to_base64(fig)}" alt="{alt}" />\n'


def _reason_of(status):
    """The reason of a 'not computed: <reason>' or 'not computed (<reason>)' status."""
    text = status[len('not computed'):].strip()
    if text.startswith(':'):
        return text[1:].strip()
    if text.startswith('(') and text.endswith(')'):
        return text[1:-1]
    return text


def _percent_list(values):
    """HVG fractions as percentages: '25%', '25% and 100%', '10%, 25% and 100%'."""
    try:
        return _and(f'{100 * float(v):g}%' for v in values)
    except (TypeError, ValueError):
        return _esc(', '.join(str(v) for v in values))


def _stages_table(stages, config, flags_given):
    """The table of the run settings and of the stages, computed or not."""
    settings = []
    if config.get('normalizations'):
        names = sorted((canonical_layer(n) for n in config['normalizations']),
                       key=layer_order_key)
        settings.append(('Normalization layers', _esc(', '.join(names))))
    if config.get('hvg_fractions'):
        settings.append(('HVG selection at the fractions',
                         _percent_list(config['hvg_fractions'])))
    if config.get('annotation_fractions'):
        with_pathway = stages.get('pathway', {}).get('computed')
        settings.append(('Cell-type annotation' + (' and pathway analysis' if with_pathway else '')
                         + ' at the HVG fractions', _percent_list(config['annotation_fractions'])))
    threshold = config.get('hvg_threshold')
    if threshold is not None:
        settings.append(('HVG threshold', _percent_list([threshold])
                         + ': the fraction of the annotation agreement, the '
                           'spatial niches and the goal-metrics step'))
    html = '<h3>What this run computed</h3>\n<table class="plain stages">\n'
    if settings:
        html += '<tr><th>Run setting</th><th colspan="2">Value</th></tr>\n'
        html += ''.join(f'<tr><td>{label}</td><td colspan="2">{value}</td></tr>\n'
                        for label, value in settings)
    html += '<tr><th>Stage</th><th>Status</th><th>Results</th></tr>\n'
    for key, stage in stages.items():
        if stage['computed']:
            partial = stage.get('partial')
            status = f'<span class="ok">{"computed in part" if partial else "computed"}</span>'
            if key == 'goal_metrics':
                if stages.get('hvg_benchmark', {}).get('computed'):
                    status += ' (in the HVG benchmark)'
                else:
                    status += (' (goal-metrics step'
                               + (f', at the HVG threshold {_percent_list([threshold])}'
                                  if threshold is not None else '') + ')')
            if partial:
                status += ': ' + _esc(partial)
        else:
            status = f'<span class="no">not computed</span>: {_reason_text(stage["reason"])}'
        link = _section_link(STAGE_SECTION[key]) if stage['computed'] else ''
        html += f'<tr><td>{stage["label"]}</td><td>{status}</td><td>{link}</td></tr>\n'
    html += '</table>\n'
    if not flags_given:
        html += _box('warn', 'The workflow did not pass its stage flags: the '
                             'stages were inferred from the files found.', 'Caution:')
    return html


def _missing_goals_html(missing):
    """One note per goal of block 4 without values: its label, its metric and
    the reason."""
    return ''.join(_box('note', f'{_esc(label)} ({_esc(metric_label)}): '
                                f'{_reason_text(reason)}.', 'Not computed:')
                   for label, metric_label, reason in missing)


def _finding_card(block):
    """One block of the decision summary: its finding, its recommendation, its
    notes and its cautions."""
    title, section = BLOCK_DISPLAY[block['name']]
    label = BLOCK_CLASS_LABEL.get(block['name'], EVIDENCE_CLASS[block['name']])
    tags = ' '.join(f'<span class="tag tag-{c.split()[0]}">{c}</span>'
                    for c in label.split('; '))
    band = ''
    if block.get('band'):
        band = (f' <span class="band band-{block["band"]}">{block["band"]}</span> '
                f'<span class="band-rule">{block.get("band_rule", "")}</span>')
    number = block['name'].split()[0]
    status = block['status']
    computed = not status.startswith('not computed')
    target = BLOCK_ANCHOR[block['name']] if computed else section
    html = (f'<div class="finding">\n<div class="finding-head">'
            f'<a href="#{target}">{title}</a> {tags}{band} '
            f'<span class="block-no">block {number}</span></div>\n')
    if not computed:
        html += (_missing_goals_html(block['missing']) if block.get('missing') else
                 _box('note', f'{_reason_text(_reason_of(status))}.', 'Not computed:'))
    else:
        finding = block['finding']
        html += finding if finding.lstrip().startswith('<') else f'<p>{finding}</p>\n'
        if block['recommendation']:
            source = (' (Supplementary Table 1)'
                      if block['name'] in RECOMMENDATION_FROM_TABLE else '')
            html += _box('rec', block['recommendation'], f'Recommendation{source}:')
        html += _missing_goals_html(block.get('missing', []))
    html += ''.join(_box('note', _esc(n)) for n in block['notes'])
    html += ''.join(_box('warn', w, 'Caution:') for w in block['warnings'])
    return html + '</div>\n'


def render_decision_summary(summary, stages_html):
    """HTML of the decision summary section: the stages of the run, then one
    card per block with its finding, its recommendation, its notes and its
    cautions. The figures and details of the blocks are in the sections that
    follow, which repeat the notes and cautions next to the figures."""
    n_ref = summary.get('n_reference_slides') or 0
    html = _heading('summary')
    html += ('<p class="lead">For each diagnostic, this summary gives what the dataset '
             'shows, how it compares with the benchmark slides where a benchmark value '
             'exists, and what Supplementary Table 1 of the BISTRO paper recommends. '
             'Figures and details follow in the sections below.</p>\n<!--input-checks-->\n')
    html += stages_html
    notes = []
    for note in summary['notes']:
        if note.startswith('not computed because'):
            continue
        if 'is itself a benchmark slide' in note:
            note = (f'this dataset is one of the benchmark slides and is left out '
                    f'of its own comparison, which uses the other {n_ref}')
        notes.append(_esc(note[0].upper() + note[1:]) + '.')
    m = re.match(r'^(.*?) \((\d+) slides', str(summary['reference_version']))
    reference = (f'Benchmark: {m.group(2) if m else n_ref} slides analysed with the same '
                 f'pipeline ({_esc(m.group(1) if m else summary["reference_version"])}).'
                 if n_ref else 'No benchmark slides: results are shown without comparison.')
    html += (f'<p class="caption">{" ".join([reference] + notes)} The decision table '
             f'decision_summary.csv beside this report holds the values of the blocks '
             f'with their benchmark median, range and percentile rank; '
             f'stages_computed.json holds the status of each stage.</p>\n')
    html += ('<h3>Findings</h3>\n<p class="caption">Tags give the kind of evidence: '
             '<span class="tag tag-statistical">statistical</span> a property of the '
             'data, <span class="tag tag-internal">internal</span> consistency within '
             'or between pipelines, <span class="tag tag-external">external</span> '
             'agreement with region annotations supplied with the dataset, the only '
             'check of biological correctness.</p>\n')
    html += ''.join(_finding_card(b) for b in summary['blocks'])
    return html


# ============================================================================
# HTML generation
# ============================================================================

REPORT_CSS = """
:root {
  --ink: #222; --muted: #5f6b76; --line: #d9dee3; --head: #1f3a56;
  --rec-bg: #eaf3fb; --rec-line: #2f75b5; --warn-bg: #fff6d6; --warn-line: #d9a400;
  --note-bg: #f2f4f6; --note-line: #9aa5b1; --ok: #1a7f37; --no: #a15c00;
}
body { font-family: Arial, Helvetica, sans-serif; max-width: 1200px; margin: 0 auto;
       padding: 20px 28px 60px; background: #fafafa; color: var(--ink); line-height: 1.5; }
h1 { color: var(--head); border-bottom: 3px solid var(--head); padding-bottom: 8px; margin-bottom: 4px; }
h2 { color: var(--head); border-bottom: 1px solid var(--line); padding-bottom: 5px; margin-top: 48px; }
h3 { color: #3a4a5a; margin-top: 28px; }
h4 { color: #3a4a5a; margin: 18px 0 4px; }
a { color: #1f5f99; }
img { max-width: 100%; height: auto; border: 1px solid #e3e6e9; border-radius: 4px; margin: 10px 0; background: #fff; }
.meta { color: var(--muted); font-size: 12px; margin-top: 0; }
.lead { color: #34404c; }
.caption { color: var(--muted); font-size: 12.5px; }
.toc { background: #fff; border: 1px solid var(--line); border-radius: 6px; padding: 10px 18px;
       margin: 18px 0 8px; font-size: 14px; }
.toc ol { margin: 6px 0 2px; padding-left: 22px; columns: 2; column-gap: 40px; }
.toc li { margin: 2px 0; }
.box { border-left: 4px solid; border-radius: 4px; padding: 8px 12px; margin: 8px 0; font-size: 13.5px; }
.box.rec { background: var(--rec-bg); border-color: var(--rec-line); }
.box.warn { background: var(--warn-bg); border-color: var(--warn-line); }
.box.note { background: var(--note-bg); border-color: var(--note-line); color: #3a4550; }
.finding { background: #fff; border: 1px solid var(--line); border-radius: 6px; padding: 10px 16px 6px; margin: 12px 0; }
.finding p, .finding ul { margin: 6px 0; font-size: 14px; }
.finding-head { font-weight: 700; font-size: 15px; }
.finding-head a { color: var(--head); text-decoration: none; margin-right: 8px; }
.tag { display: inline-block; font-size: 11px; font-weight: 600; border-radius: 10px; padding: 1px 8px;
       margin-right: 6px; vertical-align: 1px; }
.tag-statistical { background: #e4ecf5; color: #24476b; }
.tag-internal { background: #ece6f5; color: #4b2f7a; }
.tag-external { background: #e2f2e7; color: #1f5f34; }
.band { display: inline-block; font-size: 11px; font-weight: 700; border-radius: 10px; padding: 1px 8px;
        margin-right: 6px; color: #fff; vertical-align: 1px; text-transform: uppercase; }
.band-negligible { background: #2e8b57; }
.band-moderate { background: #c98a00; }
.band-concerning { background: #c0392b; }
.band-rule { font-weight: 400; font-size: 12px; color: var(--muted); }
.block-no { font-weight: 400; font-size: 11px; color: var(--muted); float: right; }
.model { display: block; font-size: 12.5px; color: var(--muted); margin-top: 4px; }
.detail { font-size: 11.5px; color: var(--muted); }
.scroll { overflow-x: auto; }
.ok { color: var(--ok); font-weight: 600; }
.no { color: var(--no); font-weight: 600; }
table.plain { border-collapse: collapse; font-size: 13px; margin: 8px 0; background: #fff; }
table.plain th, table.plain td { border: 1px solid var(--line); padding: 4px 10px; text-align: left; vertical-align: top; }
table.plain th { background: #eef1f4; }
table.dataframe { border-collapse: collapse; width: 100%; font-size: 12px; margin: 12px 0; background: #fff; }
table.dataframe th, table.dataframe td { border: 1px solid #ddd; padding: 5px 9px; text-align: right; }
table.dataframe th { background-color: var(--head); color: white; }
table.dataframe tr:nth-child(even) { background-color: #f4f6f8; }
details { margin: 14px 0; }
details summary { cursor: pointer; color: #1f5f99; font-weight: 600; }
dl.glossary { display: grid; grid-template-columns: max-content 1fr; gap: 4px 18px; font-size: 13.5px; }
dl.glossary dt { font-weight: 700; }
dl.glossary dd { margin: 0; }
"""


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
    sections = {}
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
                                'skip_batch_effect', 'skip_niche', 'skip_goal_metrics'))
    stages = resolve_stages(results_dir, config, pathway_dir=pathway_dir or None)
    skipped = {k: v['reason'] for k, v in stages.items() if v['skipped']}
    section_status = {}
    decision_status = {}
    for key, stage in stages.items():
        print(f"Stage {key}: {'computed' if stage['computed'] else 'not computed'}"
              + (f" ({stage['reason']})" if stage['reason'] else ''))
    stages_html = _stages_table(stages, config, flags_given)

    # ==== Decision summary: opens the report, written to decision_summary.csv
    #      beside it. Any failure here degrades to a message in the report;
    #      the diagnostic sections below are generated regardless.
    decision_csv = os.path.join(out_dir, 'decision_summary.csv')
    blocks = {}
    try:
        bands = load_bands(bands_path or None)
        summary = build_decision_summary(
            results_dir, reference_path=reference_path or None, bands=bands,
            pathway_dir=pathway_dir or None, dataset_name=dataset_name,
            skipped=skipped, fov_signals=config.get('fov_signals'),
            hvg_threshold=config.get('hvg_threshold'))
        sections['summary'] = render_decision_summary(summary, stages_html)
        summary['table'].to_csv(decision_csv, index=False)
        print(f"Decision summary saved: {decision_csv}")
        for block in summary['blocks']:
            print(f"  {block['name']}: {block['status']}")
            decision_status[block['name']] = block['status']
        blocks = {b['name']: b for b in summary['blocks']}
        section_status[SECTION_TITLES['summary']] = 'computed'
    except Exception as exc:
        error = f'{type(exc).__name__}: {exc}'
        sections['summary'] = (
            _heading('summary') + '<!--input-checks-->\n' + stages_html
            + _box('warn', f'The decision summary could not be generated: '
                           f'{type(exc).__name__}: {_esc(exc)}', 'Error:'))
        decision_status = {'error': error}
        section_status[SECTION_TITLES['summary']] = 'error: ' + error

    no_summary = _box('note', 'the decision summary could not be generated (see '
                              'section 1), so this part is not shown.', 'Not shown:')

    def block_body(name):
        """Figure, details, notes and cautions of a decision block, for its
        section; for a block not computed, why, and its cautions."""
        b = blocks.get(name)
        if b is None:
            return no_summary
        cautions = ''.join(_box('warn', w, 'Caution:') for w in b['warnings'])
        if b['status'].startswith('not computed'):
            return (_missing_goals_html(b['missing']) if b.get('missing')
                    else _not_computed_notice(_reason_of(b['status']))) + cautions
        out = _img(b['figure'], BLOCK_DISPLAY[name][0]) if b['figure'] is not None else ''
        out += b['details']
        out += _missing_goals_html(b.get('missing', []))
        out += ''.join(_box('note', _esc(n)) for n in b['notes'])
        return out + cautions

    def block_computed(name):
        b = blocks.get(name)
        return b is not None and not b['status'].startswith('not computed')

    def block_section_status(name):
        """Status of a section that shows one decision block: the block's."""
        b = blocks.get(name)
        return b['status'] if b is not None else \
            'not shown: the decision summary could not be generated'

    # ==== Dataset overview: spatial overview and input checks. Both are
    #      written by the batch-effect stage; when the run skipped that stage
    #      none of its files is read.
    batch_stage = stages['batch_effect']

    def find_batch_file(pattern):
        return None if batch_stage['skipped'] else find_file(results_dir, pattern)

    html = _heading('overview')
    checks_warning = ''
    cell_overview_file = find_batch_file("*cell_overview*")
    cell_overview = pd.read_csv(cell_overview_file) if cell_overview_file else None
    batch_summary_file = find_batch_file("*batch_effect_summary*")
    batch_summary = pd.read_csv(batch_summary_file) if batch_summary_file else None
    parent_dir = os.path.dirname(os.path.abspath(results_dir.rstrip(os.sep)))
    annotation_dir = stages['annotation']['source'] or os.path.join(parent_dir, 'annotation')
    reference = (read_annotation_reference(annotation_dir)
                 if stages['annotation']['computed'] else None)
    fixed_column = None
    n_cells_total = None
    facts = [('Dataset', _esc(dataset_name))]
    if batch_summary is not None and len(batch_summary):
        # the counts of the raw-count layer: every cell has a finite response there
        raw = (batch_summary[batch_summary['layer'].map(canonical_layer) == RAW_LAYER]
               if 'layer' in batch_summary.columns else batch_summary.iloc[:0])
        first = (raw if len(raw) else batch_summary).iloc[0]

        def count(column):
            value = first.get(column) if column in batch_summary.columns else None
            return int(value) if value is not None and pd.notna(value) else None

        def text_of(column):
            value = first.get(column) if column in batch_summary.columns else None
            return value if isinstance(value, str) and value else None

        if text_of('technology'):
            facts.append(('Platform', _esc(text_of('technology'))))
        fixed_column, vc = text_of('fixed_effect_column'), text_of('vc_column')
        n_model, n_fov = count('n_cells'), count('n_fov')
        n_unlabelled = count('n_cells_dropped_missing_labels')
        if n_model is not None and n_unlabelled is not None:
            n_cells_total = n_model + n_unlabelled + (count('n_cells_nonfinite_response') or 0)
            needs = _and(['a tissue label' if fixed_column in (None, 'tissue_annotations')
                          else f'a value of {_esc(fixed_column)}', 'a FOV']
                         + ([f'a value of {_esc(vc)}'] if vc else []))
            facts.append(('Cells', f'{n_cells_total:,}' + (
                f' ({n_model:,} in the FOV model: the cells with {needs})'
                if n_cells_total != n_model else '')))
        elif n_model is not None:
            facts.append(('Cells in the FOV model', f'{n_model:,}'))
        n_fov_dropped = count('n_fovs_dropped')
        if n_fov is not None and n_fov_dropped is not None:
            facts.append(('Fields of view (FOVs)', f'{n_fov + n_fov_dropped:,}' + (
                f' ({n_fov:,} in the FOV model)' if n_fov_dropped else '')))
        elif n_fov is not None:
            facts.append(('Fields of view (FOVs) in the FOV model', f'{n_fov:,}'))
        if vc and count('n_patients') is not None:
            facts.append((f'Levels of {_esc(vc)} in the FOV model',
                          f'{count("n_patients"):,}'))
    if cell_overview is not None and 'tissue' in cell_overview.columns:
        categories = sorted(set(cell_overview['tissue'].dropna().astype(str))
                            - {'', 'None', 'nan'})
        facts.append(('Tissue categories', _esc(', '.join(categories)) if categories
                      else 'none (no cell carries a tissue annotation)'))
    if reference:
        types = (f' ({", ".join(str(n) for n in reference["types"])} cell types)'
                 if reference['types'] else '')
        facts.append(('Cell-type annotation reference',
                      _esc(', '.join(reference['names'])) + types))
    elif stages['annotation']['skipped']:
        facts.append(('Cell-type annotation reference',
                      f'none: {_reason_text(stages["annotation"]["reason"])}'))
    html += ('<table class="plain">\n' + ''.join(
        f'<tr><th scope="row">{k}</th><td>{v}</td></tr>\n' for k, v in facts)
        + '</table>\n')
    overview_status = 'computed'
    if batch_stage['skipped']:
        html += _box('note', f'the spatial overview and the input checks come from '
                             f'the FOV batch-effect stage: '
                             f'{_reason_text(batch_stage["reason"])}.', 'Not computed:')
        overview_status = ('computed in part: spatial overview and input checks not '
                           f'computed ({batch_stage["reason"]})')
    elif not cell_overview_file:
        html += _box('note', 'no *cell_overview* file under the evaluation folder '
                             '(the FOV batch-effect stage writes it).', 'Not computed:')
        overview_status = ('computed in part: spatial overview and input checks not '
                           'computed (no *cell_overview*.csv under the evaluation folder)')
    else:
        fig = plot_cell_overview(cell_overview)
        if fig:
            html += '<h3>Spatial overview</h3>\n' + _img(fig, 'Spatial overview')
        html += '<h3>Pipeline diagnostics</h3>\n'
        try:
            polygons = load_annotation_polygons(results_dir)
            table, issues = build_diagnostics_table(cell_overview, polygons)
            dfig = plot_diagnostics(cell_overview, polygons)
            html += ('<p class="caption">Checks that the tissue annotations were '
                     'merged onto the right cells, in the right coordinate space, '
                     'and that every cell has a FOV, before any result is read.</p>\n'
                     + table)
            if issues:
                text = ' '.join(sentence for sentence, _ in issues)
                if any(about for _, about in issues) and \
                        fixed_column in (None, 'tissue_annotations'):
                    text += (' The tissue labels enter the FOV model as its fixed '
                             'effect (' + _section_link('fov') + ').')
                html += _box('warn', text, 'Caution:')
                checks_warning = text + ' Details: ' + _section_link('overview') + '.'
            html += _img(dfig, 'Pipeline diagnostics')
        except Exception as exc:
            html += _box('warn', f'The diagnostics could not be generated: '
                                 f'{type(exc).__name__}: {_esc(exc)}', 'Error:')
            overview_status = ('computed in part: input checks not computed '
                               f'({type(exc).__name__}: {exc})')
    sections['overview'] = html
    section_status[SECTION_TITLES['overview']] = overview_status

    # ==== FOV batch effect: library size per FOV, drift along the acquisition
    #      order (decision block 1) and the FOV effect per normalization layer
    #      (decision block 2), then the model table.
    intercepts_file = find_batch_file("*random_intercepts*")
    fov_summary_file = find_batch_file("*fov_summary*")
    tissue_ls_file = find_batch_file("*tissue_ls*")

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

    html = _heading('fov')
    html += ('<p class="lead">Whether library size differs between FOVs beyond what '
             'the tissue explains, whether that difference drifts along the FOV '
             'order (the FOV number, or the order the configuration gives), and '
             'which normalization layers remove it.</p>\n')
    if batch_stage['skipped']:
        html += _not_computed_notice(batch_stage['reason'])
        section_status[SECTION_TITLES['fov']] = 'not computed: ' + batch_stage['reason']
    elif batch_summary is None:
        html += _not_computed_notice(MISSING_INPUT['batch_effect'])
        section_status[SECTION_TITLES['fov']] = 'not computed: ' + MISSING_INPUT['batch_effect']
    else:
        section_status[SECTION_TITLES['fov']] = 'computed'
        html += ('<h3>Model</h3>\n<p class="caption">The mixed-effects linear model '
                 '(MELM) fitted to each layer, with a random intercept per FOV, and '
                 'the model without it that the likelihood-ratio test and &Delta;BIC '
                 'compare it with. The dataset configuration sets the fixed effect '
                 '(fixed_effect_column, default tissue_annotations) and the column '
                 'the FOVs are nested in (vc_column, default none); the response '
                 'follows from the layer.</p>\n' + model_table_html(batch_summary))

    fig_fov = plot_fov_heatmap(fov_summary)
    fig_tissue = plot_tissue_barplot(tissue_ls)
    if fig_fov or fig_tissue:
        html += '<h3>Library size per FOV and per tissue region</h3>\n'
        if fig_fov:
            html += _img(fig_fov, 'Mean library size per FOV')
        if fig_tissue:
            html += _img(fig_tissue, 'Mean library size per tissue region')

    fov_computed = section_status[SECTION_TITLES['fov']] == 'computed'
    drift_html = block_body(BLOCK_NAMES[0]) if fov_computed else ''
    sd_sentence = no_variability_sentence(grey_layers, 'SD of random intercepts')
    drift_comp_file = find_batch_file("*drift_comparison*")
    drift_intercepts_file = find_batch_file("*drift_intercepts*")
    fov_centers_row_file = find_batch_file("*fov_centers_row*")
    fov_centers_col_file = find_batch_file("*fov_centers_col*")
    if drift_comp_file and drift_intercepts_file:
        # Rasterized platform: schematic, drift and SD per scan direction
        drift_comp = pd.read_csv(drift_comp_file)
        drift_int = pd.read_csv(drift_intercepts_file)
        centers_row = pd.read_csv(fov_centers_row_file) if fov_centers_row_file else None
        centers_col = pd.read_csv(fov_centers_col_file) if fov_centers_col_file else None
        fig = plot_drift_comparison(drift_comp, drift_int, intercepts,
                                    centers_row, centers_col,
                                    constant=grey_layers)
        if fig:
            drift_html += ('<h4>Drift by scan direction, and FOV effect size per layer</h4>\n'
                           + _box('note', 'The acquisition order of the FOVs is not '
                                          'recorded for this platform. The text above '
                                          'uses the FOVs ranked by their number; the '
                                          'figure refits the drift for the FOVs ordered '
                                          'row by row and column by column. None of '
                                          'these orders is known to be the true one.')
                           + _img(fig, 'Drift per layer and scan direction'))
            if grey_layers:
                drift_html += f'<p class="caption">{sd_sentence}</p>\n'
    elif intercepts is not None:
        # Native FOV platform (CosMx): drift and SD per layer
        fig = plot_drift_and_sd(intercepts, constant=grey_layers)
        if fig:
            drift_html += ('<h4>Drift of raw counts, and FOV effect size per layer</h4>\n'
                           + _img(fig, 'Drift of raw counts and FOV effect size per layer'))
            if grey_layers:
                drift_html += f'<p class="caption">{sd_sentence}</p>\n'
    if drift_html or block_computed(BLOCK_NAMES[0]):
        html += '<h3 id="fov-drift">Drift along the FOV order</h3>\n' + drift_html

    residual_html = block_body(BLOCK_NAMES[1]) if fov_computed else ''
    if residual_html or block_computed(BLOCK_NAMES[1]):
        html += '<h3 id="fov-layers">FOV effect by normalization layer</h3>\n' + residual_html

    if batch_summary is not None:
        nested = 'var_vc_reml' in batch_summary.columns and np.isfinite(
            pd.to_numeric(batch_summary['var_vc_reml'], errors='coerce')).any()
        share = ('&tau;<sup>2</sup> / (&tau;<sup>2</sup> + &tau;<sup>2</sup><sub>vc</sub> '
                 '+ &sigma;<sup>2</sup>), &tau;<sup>2</sup><sub>vc</sub> being the '
                 'variance between the groups of vc_column' if nested else
                 '&tau;<sup>2</sup> / (&tau;<sup>2</sup> + &sigma;<sup>2</sup>)')
        summary_shown = summary_table_for_display(batch_summary).round(4)
        summary_css = summary_table_css(summary_shown)
        html += ('<details><summary>Model statistics per layer (table)</summary>\n'
                 '<div class="scroll">'
                 + summary_shown.to_html(index=False,
                                         classes=['dataframe', SUMMARY_TABLE_CLASS],
                                         border=0, na_rep='') + '</div>'
                 + f'<p class="caption">Selected columns of '
                   f'{os.path.basename(batch_summary_file)}, which holds every '
                   f'column. lrt_qvalue: Benjamini-Hochberg q of the likelihood-ratio '
                   f'test across the fitted layers. icc_reml: FOV variance share, '
                   f'{share}.</p>\n'
                 '</details>\n')
    sections['fov'] = html

    # ==== Variance stabilization (decision block 3) ====
    trans_summary_file = find_file(results_dir, "*transformation_summary*")
    pc1_corr_file = find_file(results_dir, "*pc1_correlation*")
    trans_summary = pd.read_csv(trans_summary_file) if trans_summary_file else None
    pc1_corr = pd.read_csv(pc1_corr_file) if pc1_corr_file else None

    html = _heading('variance')
    html += ('<p class="lead">How well each combination of normalization and '
             'transformation removes the dependence of the variance on the mean '
             '(binned coefficient of variation: lower is more stable).</p>\n')
    if trans_summary is None:
        html += _not_computed_notice(MISSING_INPUT['transformation'])
        section_status[SECTION_TITLES['variance']] = 'not computed: ' + MISSING_INPUT['transformation']
    else:
        section_status[SECTION_TITLES['variance']] = 'computed'
        variance_block = blocks.get(BLOCK_NAMES[2])
        if variance_block is not None and variance_block['figure'] is not None:
            html += '<h3>Binned CV, this dataset and the benchmark</h3>\n'
            html += block_body(BLOCK_NAMES[2])
        else:
            fig = plot_transformation_heatmap(trans_summary, metric='binned_cv')
            if fig:
                html += '<h3>Binned CV</h3>\n' + _img(fig, 'Binned CV')
    if pc1_corr is not None:
        fig = plot_pc1_heatmap(pc1_corr)
        if fig:
            html += ('<h3>First principal component and expression level</h3>\n'
                     '<p class="caption">Spearman correlation between the mean '
                     'expression of each gene and its absolute loading on the '
                     'first principal component (PC1). A value far from zero, '
                     'positive or negative, means that PC1 mainly follows '
                     'expression level; the colour shows the absolute value and '
                     'the numbers keep their sign.</p>\n'
                     + _img(fig, 'PC1 and mean expression'))
    sections['variance'] = html

    # ==== HVG selection (decision block 5) ====
    # Only the benchmark's own checkpoints are read (evaluation/hvg_benchmark/
    # checkpoints/*.csv): the batch-effect and transformation steps write
    # checkpoints of their own, which are not benchmark results. When the run
    # skipped the benchmark, the section says so and reads nothing.
    html = _heading('hvg')
    html += ('<p class="lead">Whether selecting highly variable genes gives more '
             'stable clusters than random gene sets of the same size, and at which '
             'fraction of the genes.</p>\n')
    hvg_stage = stages['hvg_benchmark']
    hvg_combined = None
    if hvg_stage['skipped']:
        html += _not_computed_notice(hvg_stage['reason'])
        section_status[SECTION_TITLES['hvg']] = 'not computed: ' + hvg_stage['reason']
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
            if 'layer' in hvg_combined.columns:
                hvg_combined['layer'] = hvg_combined['layer'].map(canonical_layer)

    if hvg_combined is not None and not hvg_combined.empty:
        section_status[SECTION_TITLES['hvg']] = 'computed'
        html += '<h3>Gain over random gene sets</h3>\n' + block_body(BLOCK_NAMES[4])
        fig = plot_hvg_vs_random(hvg_combined)
        if fig:
            html += ('<h3>Clustering stability per layer</h3>\n'
                     + _img(fig, 'Clustering stability per layer'))
        fig = plot_hvg_benchmark_panels(hvg_combined)
        if fig:
            html += ('<h3>Spatial coherence and marker AUROC</h3>\n'
                     + _img(fig, 'Spatial coherence and marker AUROC'))
        cols_to_show = [c for c in [
            'layer', 'hvg_fraction', 'clustering_stability_median_ari',
            'hvg_stability', 'random_stability_mean',
            'spatial_coherence', 'marker_auroc_mean',
        ] if c in hvg_combined.columns]
        if cols_to_show:
            html += ('<details><summary>Results per layer and fraction (table)</summary>\n'
                     '<div class="scroll">' + hvg_combined[cols_to_show].round(4).to_html(
                         index=False, classes='dataframe', border=0)
                     + '</div></details>\n')
    elif not hvg_stage['skipped']:
        html += _not_computed_notice(MISSING_INPUT['hvg_benchmark'])
        section_status[SECTION_TITLES['hvg']] = 'not computed: ' + MISSING_INPUT['hvg_benchmark']
    sections['hvg'] = html

    # ==== Normalization by analysis goal (decision block 4) ====
    html = _heading('goals')
    goal_stage = stages['goal_metrics']
    if goal_stage['computed'] and stages['hvg_benchmark']['computed']:
        goal_source = 'from the HVG benchmark'
    elif goal_stage['computed']:
        threshold = config.get('hvg_threshold')
        goal_source = 'from the goal-metrics step' + (
            f' at the HVG threshold {_percent_list([threshold])}'
            if threshold is not None else '')
    else:
        goal_source = '(not computed in this run)'
    html += ('<p class="lead">Which normalization suits which analysis: spatial '
             f'coherence and marker AUROC {goal_source}, and how evenly the '
             'selected genes cover the Hallmark pathways.</p>\n')
    html += block_body(BLOCK_NAMES[3])
    sections['goals'] = html
    section_status[SECTION_TITLES['goals']] = block_section_status(BLOCK_NAMES[3])

    # ==== Cell typing: maps and composition of the cell types of each layer,
    #      then the agreement between layers (decision block 6) ====
    positions = {}

    def cell_positions():
        if 'value' not in positions:
            positions['value'] = load_cell_positions(results_dir, cell_overview)
        return positions['value']

    def map_caption(pos):
        """How many cells a map shows."""
        n = len(pos)
        total = max(n_cells_total or 0, pos.attrs.get('n_total') or 0, n)
        return (f'All {n:,} cells' if n >= total else
                f'{n:,} of {total:,} cells, drawn at random with a fixed seed')

    no_positions = _box('note', 'no cell positions with cell identifiers were found '
                                '(the cell overview of the FOV batch-effect stage, or '
                                'norm/*_metadata.csv).', 'Maps not drawn:')

    def label_maps(labels, title, shared_legend=True):
        """The maps of one kind of label, or a note on why they are not drawn."""
        try:
            pos = cell_positions()
            fig = plot_label_maps(pos, labels, title, shared_legend=shared_legend)
        except Exception as exc:
            return None, _box('note', f'{type(exc).__name__}: {_esc(exc)}.',
                              'Maps not drawn:')
        return (fig, map_caption(pos)) if fig is not None else (None, no_positions)

    anno_stage = stages['annotation']
    ari_stage = stages['annotation_agreement']
    ari_file = None if ari_stage['skipped'] else _find_input(
        results_dir, 'annotation_agreement', '*pairwise_ari*', also_skip=('niche',))
    caveat = ''.join(_box('warn', w, 'Caution:')
                     for w in blocks.get(BLOCK_NAMES[5], {}).get('warnings', []))
    html = _heading('celltypes')
    if anno_stage['skipped']:
        html += _not_computed_notice(anno_stage['reason'])
        section_status[SECTION_TITLES['celltypes']] = 'not computed: ' + anno_stage['reason']
    else:
        threshold = config.get('hvg_threshold')
        if threshold is None:
            threshold = ari_fraction(ari_file)
        frac, labels = read_annotations(annotation_dir, threshold)
        if labels:
            section_status[SECTION_TITLES['celltypes']] = 'computed' if ari_file else (
                'computed in part: agreement between normalizations not computed ('
                + (ari_stage['reason'] or MISSING_INPUT['annotation_agreement']) + ')')
            pct = _percent_list([frac])
            why = ('the HVG threshold of the run'
                   if threshold is not None and abs(frac - threshold) < 1e-9 else
                   'the largest annotated fraction below 100%' if frac < 1.0 else
                   'no fraction below 100% was annotated')
            ref_text = (f' with the reference {_esc(", ".join(reference["names"]))}'
                        if reference else '')
            html += (f'<p class="lead">Cell types assigned by InSituType{ref_text} '
                     f'after each normalization, on the HVGs at the fraction {pct} '
                     f'({why}).</p>\n')
            fig, caption = label_maps(
                labels, f'Cell types per normalization layer (HVG fraction {pct})')
            if fig is not None:
                html += ('<h3>Cell-type maps</h3>\n' + _img(fig, 'Cell-type maps')
                         + f'<p class="caption">{caption}; grey: cells without a '
                           f'label in that layer.</p>\n')
            else:
                html += caption
            fig = plot_label_composition(
                labels, f'Cell-type composition per layer (HVG fraction {pct})')
            if fig is not None:
                html += '<h3>Composition</h3>\n' + _img(fig, 'Cell-type composition')
        else:
            html += _not_computed_notice(
                f'no annotation/*_HVG_*_annotation.csv in {annotation_dir}')
            section_status[SECTION_TITLES['celltypes']] = (
                'not computed: no annotation files in ' + annotation_dir)
    if ari_file:
        ari_df = pd.read_csv(ari_file, index_col=0)
        html += '<h3 id="celltypes-agreement">Agreement between normalizations</h3>\n'
        html += block_body(BLOCK_NAMES[5])
        fig = plot_ari_heatmap(ari_df)
        if fig:
            html += '<h4>Pairwise agreement</h4>\n' + _img(fig, 'Pairwise ARI')
        html += ('<details><summary>Pairwise ARI matrix (table)</summary>\n'
                 '<div class="scroll">' + ari_df.round(4).to_html(classes='dataframe', border=0)
                 + '</div></details>\n')
    elif not anno_stage['skipped']:
        html += ('<h3 id="celltypes-agreement">Agreement between normalizations</h3>\n'
                 + _not_computed_notice(ari_stage['reason']
                                        or MISSING_INPUT['annotation_agreement'])
                 + caveat)
    else:
        html += caveat
    sections['celltypes'] = html

    # ==== Spatial niches (decision block 7), and the niche maps at the
    #      setting the block shows ====
    html = _heading('niches')
    html += ('<p class="lead">Spatial niches identified with BANKSY on each '
             'normalization layer, and how they compare between layers and with '
             'region annotations where these were supplied.</p>\n')
    html += block_body(BLOCK_NAMES[6])
    niche_stage = stages['niche']
    if niche_stage['computed'] and niche_stage['source']:
        setting = blocks.get(BLOCK_NAMES[6], {}).get('setting')
        if setting is None:
            grid = set()
            for path in glob(os.path.join(niche_stage['source'], '*_niche_labels_*.csv')):
                m = re.search(r'_lambda([0-9.]+)_res([0-9.]+)\.csv$', path)
                if m:
                    grid.add((float(m.group(1)), float(m.group(2))))
            try:
                niche_cfg = load_bands(bands_path or None)['spatial_niches']
            except Exception:
                niche_cfg = {'default_setting': {'lambda': np.nan, 'resolution': np.nan}}
            setting = niche_setting(grid, niche_cfg)
        niche_labels = read_niche_labels(niche_stage['source'], setting) if setting else {}
        if not niche_labels:
            html += _box('note', 'no table of niche labels (*_niche_labels_*.csv) in '
                                 f'{_esc(niche_stage["source"])}.', 'Maps not drawn:')
        else:
            fig, caption = label_maps(
                niche_labels, f'Niches per normalization layer (lambda {setting[0]:g}, '
                              f'resolution {setting[1]:g})', shared_legend=False)
            if fig is not None:
                html += ('<h3>Niche maps</h3>\n' + _img(fig, 'Niche maps')
                         + f'<p class="caption">{caption}. Each layer numbers its '
                           f'niches on its own, so the colours of one panel do not '
                           f'match those of another; grey: cells without a niche '
                           f'label.</p>\n')
            else:
                html += caption
    sections['niches'] = html
    section_status[SECTION_TITLES['niches']] = block_section_status(BLOCK_NAMES[6])

    sections['summary'] = sections['summary'].replace(
        '<!--input-checks-->', _box('warn', checks_warning, 'Caution:') if checks_warning else '')

    # ==== Abbreviations and terms ====
    sections['glossary'] = (
        _heading('glossary') + '<dl class="glossary">\n'
        + ''.join(f'<dt>{term}</dt><dd>{meaning}</dd>\n' for term, meaning in GLOSSARY)
        + '</dl>\n')
    plt.close('all')

    # ==== Assemble HTML ====
    toc = ('<nav class="toc"><b>Contents</b><ol>\n'
           + ''.join(f'<li><a href="#{a}">{t}</a></li>\n'
                     for a, t in REPORT_SECTIONS[:-1])
           + f'</ol><a href="#{REPORT_SECTIONS[-1][0]}">{REPORT_SECTIONS[-1][1]}</a></nav>\n')
    body = ''.join(f'<section>\n{sections[a]}</section>\n' for a, _ in REPORT_SECTIONS)
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>BISTRO report: {_esc(dataset_name)}</title>
<style>{REPORT_CSS}
{summary_css}
</style>
</head>
<body>
<h1>BISTRO report: {_esc(dataset_name)}</h1>
<p class="meta">Generated: {timestamp}</p>
{toc}
{body}
<hr>
<p class="meta">End of BISTRO report.</p>
</body>
</html>"""

    with open(output_html, 'w') as f:
        f.write(html)
    print(f"Report saved: {output_html}")

    # ==== stages_computed.json beside the report: the configuration the
    #      workflow passed, the stages, the status of every section but the
    #      glossary (keyed by its title) and of every decision block ====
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
            'skip_goal_metrics': config.get('skip_goal_metrics'),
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
    p.add_argument("--skip_goal_metrics", default="",
                   help="'true' when the run did not compute spatial coherence and "
                        "marker AUROC without the HVG benchmark (step goal_metrics); "
                        "empty: inferred from the files")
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
                        "(recorded in stages_computed.json)")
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
        'skip_goal_metrics': parse_flag(args.skip_goal_metrics),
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