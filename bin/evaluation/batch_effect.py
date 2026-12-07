#!/usr/bin/env python
"""
BISTRO Batch Effect Evaluation
==============================

Evaluates the intra-slide batch effect between fields of view (FOVs) for
each normalization method by fitting an OLS model (tissue only) and a
Mixed-Effects Linear Model (MELM) with FOV as a random intercept.

Each layer is first assigned to a response class from its float64 row sums:
library_size (modelled on log(1 + row sum)), pearson_residual (scTransform,
SpaNorm-pearson: modelled on the bounded per-cell mean residual) or
constant_sum (CP100, CP10K, CPM; scran where its size factors are
extrapolated: every cell has the same total, no model is defined, the layer
is reported as not applicable).

Implements the batch-effect evaluation of the BISTRO manuscript (Methods,
"Batch-effect evaluation").

Outputs
-------
  {dataset}_batch_effect_summary.csv
      One row per normalization layer, failed layers included, with
      response_class and fit_status. For a fitted layer: AIC and BIC of both
      models, delta-BIC, the LRT statistic and p-value, tau-squared with its
      bootstrap interval, sigma-squared, the FOV variance share (icc_reml)
      with its interval, the shrinkage factor, the drift of the random
      intercepts on the FOV index (Pearson r, p-value, slope, standard error)
      and, for the library-size class, the end-to-end bias shift.

  {dataset}_random_intercepts.csv
      Per-FOV random intercepts across all normalizations, with the cells of
      the FOV in the model, the shrinkage factor and, for the library-size
      class, the relative bias b_j = exp(u_j) - 1 (Equation 4). A
      constant-sum layer contributes one row per FOV without values.

  {dataset}_batch_effect_models.pkl
      Per layer, the result dictionary. With --save_models light (default)
      the models are reduced to their parameter tables, cov_re, vcomp, scale,
      llf, converged and nobs, beside the intercepts and the bootstrap draws;
      with --save_models full they are the statsmodels results objects.

  {dataset}_fov_summary.csv
      Per-FOV mean library size with spatial coordinates (fov_center_x_um,
      fov_center_y_um), computed on raw counts. Used for the rasterized
      FOV heatmap in the HTML report.

  {dataset}_tissue_ls.csv
      Per-tissue-region mean and standard deviation of library size,
      computed on raw counts. Used for the tissue barplot in the HTML report.

  With --fov_signals (the per-FOV quality-control signal diagnostic):

  {dataset}_fov_signals.csv
      Per FOV: the FOV index (fov_rank), the cell density (n_cells), the mean
      of each configured per-cell signal column, the tissue composition and,
      when configured, the transcript assignment fraction.

  {dataset}_signal_drift_summary.csv
      One row per signal: the FOV variance and its likelihood-ratio test
      (per-cell signals, the mixed model of the stage with the signal as the
      response), the drift on the FOV index with its Benjamini-Hochberg
      adjusted p-value, and the correlation of the signal's FOV effect with
      that of library size (cross_signal_r).

  {dataset}_signal_intercepts.csv
      Per FOV and signal: the REML random intercept (per-cell signals) or the
      residual given the tissue composition (per-FOV signals).

Usage
-----
    python batch_effect.py \\
        --zarr /path/to/dataset.zarr \\
        --nextflow_output /path/to/nextflow_output/ \\
        --technology CosMx \\
        --tissue_annotation /path/to/annotations.csv \\
        --output_dir /path/to/output/
"""

import argparse
import gc
import os
import pickle
import sys
import traceback

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import pearsonr

# Add utils to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'utils'))
from helpers import (
    calculate_library_size, var_ci_chisq, lrt_pvalue, bootstrap_var_ci,
    classify_layer_response, LRT_ZERO_TOL, MELM_FIT_KWARGS,
)
from data_loader import (
    load_spatialdata, discover_norm_layers, load_layer_into_spatialdata,
    unload_layer, load_fov_from_metadata, load_tissue_annotations,
)


# ============================================================================
# Constants of the stage
# ============================================================================

# Date-stamped version of the stage, bumped on every change of this file or of
# the helpers it calls. It stamps the rows and the checkpoints when the code
# does not run from a git checkout (see _code_version).
BATCH_EFFECT_VERSION = '2026-11-11'

# Pearson-residual layers: every residual is bounded at +/- sqrt(N / 30) before
# the per-cell mean is taken, N the cells modelled. This is the bound
# Seurat's SCTransform applies to its own residuals.
RESIDUAL_BOUND_DIVISOR = 30
# resp_extreme_share: the 0.1 percent most deviant cells, at least 10 cells.
EXTREME_SHARE_FRACTION = 0.001
EXTREME_SHARE_MIN_CELLS = 10
# tau2_at_boundary: tau2_reml below this fraction of sigma2_reml. A boundary
# fit reports a variance of about 1e-10 sigma2, never exactly 0.
BOUNDARY_TAU2_FRACTION = 1e-8
# Nested rows: drift_note when the patient variance exceeds this fraction of
# the FOV (core) variance.
DRIFT_NOTE_PATIENT_FRACTION = 0.1
DRIFT_NOTE_TEXT = ('within-patient intercepts; near nominal only when the '
                   'patient variance is small')

FIT_STATUS_FITTED = 'fitted'
FIT_STATUS_NOT_CONVERGED = 'fitted_not_converged'
FIT_STATUS_CONSTANT = 'not_applicable_constant_library_size'
LRT_REFERENCE = '0.5*chi2_1+0.5*chi2_0'
BIC_CONVENTION = 'residual_variance_counted'


def _code_version():
    """
    Version stamp of the running code: the short hash of
    ``git rev-parse --short HEAD`` when this file sits in a git checkout whose
    top level is the repository root, else BATCH_EFFECT_VERSION.
    """
    import subprocess
    repo = os.path.realpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                         '..', '..'))
    try:
        top = subprocess.run(['git', '-C', repo, 'rev-parse', '--show-toplevel'],
                             capture_output=True, text=True, timeout=30)
        if top.returncode != 0 or os.path.realpath(top.stdout.strip()) != repo:
            return BATCH_EFFECT_VERSION
        rev = subprocess.run(['git', '-C', repo, 'rev-parse', '--short', 'HEAD'],
                             capture_output=True, text=True, timeout=30)
        if rev.returncode == 0 and rev.stdout.strip():
            return rev.stdout.strip()
    except Exception:
        pass
    return BATCH_EFFECT_VERSION


# ============================================================================
# FOV index
# ============================================================================

def read_fov_order(path):
    """
    Read a FOV order file: a CSV with the columns fov and order, one row per
    FOV. Returns the order as a Series indexed by the integer FOV identifier.
    """
    table = pd.read_csv(path)
    missing = [c for c in ('fov', 'order') if c not in table.columns]
    if missing:
        raise ValueError(f"{path}: column(s) {', '.join(missing)} missing; "
                         f"the file needs the columns fov and order")
    table = table.dropna(subset=['fov'])
    fov = table['fov'].astype(int)
    if fov.duplicated().any():
        raise ValueError(f"{path}: {int(fov.duplicated().sum())} FOVs are "
                         f"listed more than once")
    order = pd.to_numeric(table['order'], errors='coerce')
    return pd.Series(order.to_numpy(dtype=float), index=fov.to_numpy())


def fov_index_of(fovs, fov_order=None):
    """
    FOV index of each FOV in fovs: its rank (0 to J - 1) among them, sorted by
    identifier or, when fov_order is given, by that order. Returns a Series
    indexed by the integer FOV identifier, sorted by it.

    With fov_order every FOV must have an order and no two FOVs the same one.
    """
    ids = np.sort(pd.unique(pd.Series(list(fovs)).astype(int)))
    if fov_order is None:
        return pd.Series(np.arange(len(ids)), index=ids)
    order = fov_order.reindex(ids)
    if order.isna().any():
        without = order.index[order.isna()].tolist()
        raise ValueError(f"{len(without)} of {len(ids)} FOVs have no order in "
                         f"the FOV order file: {without[:10]}")
    if order.duplicated().any():
        raise ValueError(f"{int(order.duplicated().sum())} FOVs share their "
                         f"order with another FOV in the FOV order file")
    return pd.Series(np.argsort(np.argsort(order.to_numpy(), kind='stable'),
                                kind='stable'), index=ids)


# ============================================================================
# Responses
# ============================================================================

def _mean_residual_clipped(matrix, rows, bound, chunk_elements=20_000_000):
    """
    Per-cell mean of the residuals after bounding every entry at +/- bound.

    Accumulated in float64 by row chunks over the (float32) layer; the layer
    is never copied as a whole.

    Parameters
    ----------
    matrix : 2-D array (cells x genes)
        The residual layer.
    rows : np.ndarray of int
        Positions of the cells to compute (the cells modelled).
    bound : float
        The bound B; entries are clipped to [-B, B].

    Returns
    -------
    (mean, n_clipped, n_cells_clipped)
        mean : float64 array, one value per requested cell
        n_clipped : number of entries the bound moved
        n_cells_clipped : number of cells with at least one moved entry
    """
    n_genes = matrix.shape[1]
    step = max(1, int(chunk_elements // max(n_genes, 1)))
    out = np.empty(len(rows), dtype=np.float64)
    n_clipped = 0
    n_cells_clipped = 0
    for start in range(0, len(rows), step):
        idx = rows[start:start + step]
        block = np.asarray(matrix[idx], dtype=np.float64)
        moved = np.abs(block) > bound
        per_cell = moved.sum(axis=1)
        n_clipped += int(per_cell.sum())
        n_cells_clipped += int((per_cell > 0).sum())
        np.clip(block, -bound, bound, out=block)
        out[start:start + len(idx)] = block.sum(axis=1) / n_genes
    return out, n_clipped, n_cells_clipped


def _extreme_share(y, levels):
    """
    Share of the response's sum of squares about the fixed-effect level means
    carried by the EXTREME_SHARE_FRACTION most deviant cells (at least
    EXTREME_SHARE_MIN_CELLS cells). Near the fraction itself for a
    well-behaved response; near 1 when a few cells set the variance.
    """
    y = np.asarray(y, dtype=np.float64)
    centred = y - pd.Series(y).groupby(np.asarray(levels), observed=True).transform('mean').to_numpy()
    sq = centred ** 2
    total = float(sq.sum())
    if not np.isfinite(total) or total <= 0:
        return np.nan
    k = int(min(len(sq), max(EXTREME_SHARE_MIN_CELLS,
                             np.ceil(EXTREME_SHARE_FRACTION * len(sq)))))
    return float(np.sort(sq)[-k:].sum() / total)


def _light_model(results):
    """
    What the light pickle keeps of a fitted model: the parameter tables and,
    for a mixed model, cov_re, vcomp, scale and the convergence flag; llf and
    nobs for both. Enough to recompute every criterion and the FOV variance
    share without a refit.
    """
    if results is None:
        return None
    out = {'params': results.params, 'bse': results.bse,
           'llf': float(results.llf), 'nobs': float(results.nobs)}
    if hasattr(results, 'cov_re'):
        out.update({'cov_re': results.cov_re,
                    'vcomp': np.asarray(results.vcomp, dtype=float),
                    'scale': float(results.scale),
                    'converged': bool(results.converged)})
    return out


# ============================================================================
# Core analysis: process a single normalization layer
# ============================================================================

def evaluate_batch_effect_single_layer(
    sd_obj,
    layer_name,
    dataset_name,
    technology,
    libsize_column='library_size',
    tissue_column='tissue_annotations',
    fov_column='fov',
    use_log=True,
    n_jobs=None,
    ci_scheme="cluster",
    n_boot_ci=200,
    vc_column=None,
    diagnostic_fov_ols=False,
    save_models='light',
    gate=None,
    code_version=None,
    fov_order=None,
):
    """
    Evaluate the FOV-based batch effect of one normalization layer.

    The layer is first assigned to a class from its float64 row sums
    (helpers.classify_layer_response), before any model is fitted:

      - ``library_size``: the response is y_i = log(1 + L_i), L_i the float64
        row sum of the layer.
      - ``pearson_residual`` (scTransform, SpaNorm-pearson): the row sum is a
        signed total of residuals, not a library size. The response is the
        per-cell mean of the residuals after bounding every entry at
        +/- sqrt(N / 30), N the cells modelled. No relative bias and no bias
        shift is formed.
      - ``constant_sum`` (CP100, CP10K, CPM; scran where its size factors are
        extrapolated): every cell has the same total, the response has no
        variance and the models are not defined. No model is fitted; the row
        is written with fit_status 'not_applicable_constant_library_size' and
        every statistic NaN.

    For the two fitted classes (Methods, "Batch-effect evaluation", of the
    BISTRO manuscript):

      - Equation 1 (LR model):
            y_i = b0 + sum_k(bk * I[tissue_i = k]) + e_i
        Fitted via OLS with tissue region as the sole fixed effect.

      - Equation 2 (MELM):
            y_i = b0 + sum_k(bk * I[tissue_i = k]) + u_j[i] + e_i
        where u_j ~ N(0, tau^2) is the FOV-specific random intercept.
        Fitted twice (Powell): with ML for BIC/AIC and the likelihood ratio
        test, and with REML for the variance components and the per-FOV
        random intercepts.

      - Equation 3 (Likelihood ratio test):
            Lambda = 2 * (loglik_MELM - loglik_LR)
        referenced to the boundary mixture 0.5*chi2_1 + 0.5*chi2_0, since
        the FOV variance cannot be negative: p = 0.5 P(chi2_1 >= Lambda) for
        Lambda > 0 and p = 1 for Lambda = 0 (a statistic below
        helpers.LRT_ZERO_TOL counts as zero).

      - Delta BIC = BIC_LR - BIC_MELM, both criteria counting the residual
        variance, so that Delta BIC = Lambda - log(N).

      - With vc_column (the patient of a tissue microarray, TMA), FOVs are
        nested in it:
            y_i = b0 + sum_k(bk * I[tissue_i = k]) + v_p[i] + u_j[i] + e_i
        v_p ~ N(0, sigma_p^2) is the patient intercept shared by that
        patient's FOVs and u_j ~ N(0, tau^2) the FOV intercept within it.
        The LRT and Delta BIC then compare with the model that keeps v_p.

      - FOV variance share (intraclass correlation), from the REML fit:
            rho = tau^2 / (tau^2 + sigma^2)
        nested: tau^2 / (tau^2 + sigma_p^2 + sigma^2), with the patient share
        sigma_p^2 / (tau^2 + sigma_p^2 + sigma^2) beside it.

      - Equation 4 (Relative bias per FOV), library-size class only:
            b_j = exp(u_hat_j) - 1

      - Interval of tau^2 and of the share: nonparametric cluster bootstrap.
        The top-level groups (FOVs, or patients with their FOVs when nested)
        are resampled with replacement, the REML MELM is refitted, and the
        percentile interval is taken over the refits.

      - Drift: ordinary least-squares regression of u_j on the FOV index, the
        rank of FOV j among the FOVs sorted by identifier (0 to J - 1) or,
        with fov_order, sorted by that order. The
        end-to-end bias shift, 100 (exp((J - 1) |slope|) - 1) percent, is the
        fitted difference between the last and the first FOV (library-size
        class only). The regression on the identifier itself is kept as a
        secondary set of columns.

    Parameters
    ----------
    sd_obj : spatialdata.SpatialData
        SpatialData object with 'filtered' table. The layer must have been
        loaded with data_loader.load_layer_into_spatialdata, which also stores
        obs['rowsum64__<layer>'].
    layer_name : str
        Name of the normalization layer to evaluate (e.g. 'cpm', 'scTransform').
    dataset_name : str
        Name of the dataset, used for labeling output rows.
    technology : str
        iST platform name ('CosMx', 'Xenium', 'MERSCOPE').
    libsize_column, use_log :
        Accepted and ignored: the class of the layer decides the response
        and its transform.
    tissue_column : str, optional
        Column name of the fixed effect in obs (default 'tissue_annotations').
    fov_column : str, optional
        Column name for FOV identifier in obs (default 'fov').
    n_boot_ci : int, optional
        Number of bootstrap iterations (default 200). 0 skips the bootstrap
        (preview mode): intervals NaN, ci_method 'none'.
    vc_column : str, optional
        obs column FOVs are nested in (the TMA's patient).
    diagnostic_fov_ols : bool, optional
        Also fit the OLS with tissue plus FOV dummies and write aic_with_fov
        and bic_with_fov (default False: both NaN). Its dense design matrix
        sets the memory peak of the stage.
    save_models : {'light', 'full'}
        What the returned dictionary holds for the fitted models: 'light' the
        parameter tables, cov_re, vcomp, scale, llf, converged and nobs;
        'full' the statsmodels results objects.
    gate : dict, optional
        Result of classify_layer_response when the caller already ran it.
    code_version : str, optional
        Version stamp written to the row (default _code_version()).
    fov_order : pd.Series, optional
        Order of each FOV, indexed by FOV identifier (read_fov_order). The FOV
        index is then the rank of the FOV in this order and the intercepts
        table carries it in the column fov_index.

    Returns
    -------
    dict
        Every scalar entry is a column of the summary row. The non-scalar
        entries are the per-FOV intercepts table
        ('random_effects_mixedlm_model_random_intercept'), the bootstrap
        draws ('bootstrap_draws') and the four model entries.
    """
    from scipy.stats import linregress

    print(f"Evaluating batch effect for layer: {layer_name}")

    adata = sd_obj.tables['filtered']
    matrix = adata.layers[layer_name]
    rowsum_col = f'rowsum64__{layer_name}'
    if rowsum_col not in adata.obs.columns:
        raise KeyError(
            f"obs['{rowsum_col}'] is missing: load the layer with "
            f"data_loader.load_layer_into_spatialdata")
    rowsum64 = adata.obs[rowsum_col].to_numpy(dtype=np.float64)
    n_genes = int(matrix.shape[1])
    if code_version is None:
        code_version = _code_version()

    # ---- Class of the layer, before any fit ----
    if gate is None:
        gate = classify_layer_response(rowsum64, layer_name, len(rowsum64))
    response_class = gate['response_class']
    print(f"  Response class: {response_class} "
          f"(median row sum {gate['rowsum_median']:.6g}, share within "
          f"tolerance {gate['share_within_tol']:.6f}, "
          f"{gate['n_neg_rowsum']} negative and "
          f"{gate['n_nonfinite_rowsum']} non-finite row sums)")

    # ---- Modelling frame: the cells with a fixed-effect label, a FOV and,
    #      when nested, a patient ----
    nested = bool(vc_column and vc_column in adata.obs.columns)
    label_cols = [tissue_column, fov_column] + ([vc_column] if nested else [])
    df = adata.obs[label_cols].copy()
    df['_pos'] = np.arange(len(df))
    # A blank label is a missing label, not a level of its own.
    for col in [tissue_column] + ([vc_column] if nested else []):
        if not pd.api.types.is_numeric_dtype(df[col]):
            df[col] = df[col].astype(object).where(
                df[col].astype(str).str.strip() != '', np.nan)
    n_cells_all = len(df)
    fovs_all = set(df[fov_column].dropna().unique())
    df.dropna(inplace=True)
    n_cells_dropped = n_cells_all - len(df)
    n_fovs_dropped = len(fovs_all - set(df[fov_column].unique()))
    if n_cells_dropped:
        print(f"  {n_cells_dropped} cells without a label dropped "
              f"({n_fovs_dropped} FOVs dropped with them)")

    df[tissue_column] = df[tissue_column].astype('category')
    df[fov_column] = df[fov_column].astype('int')
    df['fov_complete'] = 'FOV' + df[fov_column].astype(str)
    fov_col = 'fov_complete'

    # Without an extra variance component FOV is the grouping factor. With one
    # (the TMA's patient) FOVs are nested in it: the patient is the group and the
    # FOV a variance component inside it, so the cores of one patient share that
    # patient's intercept and the FOV variance is what remains within a patient.
    if nested:
        df[vc_column] = df[vc_column].astype(str).astype('category')
        n_per_fov = df.groupby(fov_col)[vc_column].nunique()
        if (n_per_fov > 1).any():
            raise ValueError(
                f"{int((n_per_fov > 1).sum())} FOVs span more than one "
                f"'{vc_column}'; FOVs must be nested in '{vc_column}'.")
        group_col = vc_column
        vc_formula = {'fov': f"0 + C({fov_col})"}
        print(f"  Nested design: {df[fov_col].nunique()} FOVs in "
              f"{df[vc_column].nunique()} levels of '{vc_column}'")
    else:
        group_col = fov_col
        vc_formula = None

    # ---- Response of the class ----
    nan = np.nan
    residual_bound, n_clipped, n_cells_clipped = nan, nan, nan
    n_cells_nonfinite_response = 0
    y_col = None
    if response_class == 'library_size':
        y_col = 'log_LS'
        df[y_col] = np.log1p(rowsum64[df['_pos'].to_numpy()])
        response_scale = 'log1p'
    elif response_class == 'pearson_residual':
        y_col = 'mean_residual'
        residual_bound = float(np.sqrt(len(df) / RESIDUAL_BOUND_DIVISOR))
        y, n_clipped, n_cells_clipped = _mean_residual_clipped(
            matrix, df['_pos'].to_numpy(), residual_bound)
        df[y_col] = y
        response_scale = 'residual_mean'
        print(f"  Per-cell mean residual, entries bounded at +/- "
              f"{residual_bound:.4f}: {n_clipped} entries moved in "
              f"{n_cells_clipped} cells")
    else:
        response_scale = None

    if y_col is not None:
        bad = ~np.isfinite(df[y_col].to_numpy(dtype=float))
        n_cells_nonfinite_response = int(bad.sum())
        if n_cells_nonfinite_response:
            print(f"  WARNING: {n_cells_nonfinite_response} cells with a "
                  f"non-finite response dropped")
            df = df.loc[~bad].copy()
            df[tissue_column] = df[tissue_column].cat.remove_unused_categories()
            if nested:
                df[vc_column] = df[vc_column].cat.remove_unused_categories()

    n_cells = int(len(df))
    n_fov = int(df[fov_col].nunique())
    n_patients = int(df[vc_column].nunique()) if nested else nan
    cells_per_fov = df.groupby(fov_column).size()

    result = {
        'layer': layer_name,
        'dataset': dataset_name,
        'technology': technology,
        # Model comparison (from the ML fit)
        'aic_no_fov': nan, 'bic_no_fov': nan,
        'aic_with_fov': nan, 'bic_with_fov': nan,
        'aic_melm': nan, 'bic_melm': nan,
        'delta_bic': nan,
        'lrt_pvalue': nan,
        # Variance estimates
        'var_random_intercept_ml': nan,
        'var_random_intercept_reml': nan,
        'var_ci_lower': nan, 'var_ci_upper': nan,
        'ci_method': 'none',
        # Drift (REML intercepts against the FOV index, and the identifier)
        'drift_pearson_r': nan, 'drift_pearson_p': nan,
        'drift_slope': nan, 'drift_slope_se': nan,
        'drift_axis': 'rank',
        'drift_response': 'random_intercept',
        'drift_pearson_r_fovid': nan, 'drift_pearson_p_fovid': nan,
        'drift_slope_fovid': nan, 'drift_slope_se_fovid': nan,
        'n_nonfinite_intercepts': 0,
        # Response
        'response_is_library_size': bool(gate['n_neg_rowsum'] == 0
                                         and gate['n_nonfinite_rowsum'] == 0),
        'response_scale': response_scale,
        'response_sd': nan,
        # True iff the class is constant_sum; response_class carries the class.
        'response_degenerate': response_class == 'constant_sum',
        'lrt_reference': LRT_REFERENCE,
        'vc_column': vc_column if vc_column else '',
        'var_vc_reml': nan,
        'model_structure': f'fov_in_{vc_column}' if nested else 'fov',
        'fixed_effect_column': tissue_column,
        # Class gate
        'response_class': response_class,
        'response': gate['response'],
        'fit_status': FIT_STATUS_CONSTANT,
        'rowsum_median': gate['rowsum_median'],
        'rowsum_rel_spread': gate['rowsum_rel_spread'],
        'share_within_tol': gate['share_within_tol'],
        'n_zero_rowsum': gate['n_zero_rowsum'],
        'n_neg_rowsum': gate['n_neg_rowsum'],
        'n_nonfinite_rowsum': gate['n_nonfinite_rowsum'],
        'class_name_check': gate['class_name_check'],
        # Design
        'n_cells': n_cells,
        'n_fov': n_fov,
        'n_patients': n_patients,
        'n_genes': n_genes,
        'n_cells_dropped_missing_labels': int(n_cells_dropped),
        'n_fovs_dropped': int(n_fovs_dropped),
        'n_cells_nonfinite_response': n_cells_nonfinite_response,
        # Fits
        'converged_ml': nan, 'converged_reml': nan,
        'sigma2_ml': nan, 'sigma2_reml': nan,
        'icc_reml': nan, 'icc_patient_reml': nan,
        'icc_ci_lower': nan, 'icc_ci_upper': nan,
        'icc_patient_ci_lower': nan, 'icc_patient_ci_upper': nan,
        'tau2_at_boundary': nan,
        'lrt_statistic': nan,
        'lrt_zero_tol': LRT_ZERO_TOL,
        'log_n_cells': float(np.log(n_cells)) if n_cells > 0 else nan,
        'bic_convention': BIC_CONVENTION,
        'n_boot_ci': int(n_boot_ci),
        'n_boot_ok': 0, 'n_boot_failed': 0,
        'bias_shift_pct': nan,
        'shrinkage_factor': nan,
        'residual_bound': residual_bound,
        'n_clipped': n_clipped,
        'n_cells_clipped': n_cells_clipped,
        'resp_extreme_share': nan,
        'drift_note': '',
        'code_version': code_version,
        # Non-scalar entries
        'model_no_fov': None,
        'model_with_fov': None,
        'mixedlm_model_ml': None,
        'mixedlm_model_reml': None,
        'random_effects_mixedlm_model_random_intercept': None,
        'bootstrap_draws': None,
    }

    def _finish_intercepts(re_df):
        re_df['layer'] = layer_name
        re_df['dataset'] = dataset_name
        re_df['response_class'] = response_class
        re_df['fit_status'] = result['fit_status']
        re_df['n_cells'] = re_df['fov'].map(cells_per_fov).astype('Int64')
        if fov_order is not None:
            re_df.insert(1, 'fov_index', re_df['fov'].map(
                fov_index_of(re_df['fov'], fov_order)).astype(int))
        return re_df

    # ---- Constant-sum layer: no response, no fit ----
    if response_class == 'constant_sum':
        print(f"  Constant library size by construction: the FOV models are "
              f"not defined; no model is fitted.")
        per_fov = (df.groupby(fov_column, observed=True)[vc_column].first()
                   if nested else None)
        re_df = pd.DataFrame({'fov': np.sort(df[fov_column].unique())})
        re_df['random_intercept'] = nan
        if nested:
            re_df[vc_column] = re_df['fov'].map(per_fov).astype(str)
            re_df[f'{vc_column}_intercept'] = nan
        re_df['relative_bias'] = nan
        re_df = _finish_intercepts(re_df)
        re_df['shrinkage'] = nan
        result['random_effects_mixedlm_model_random_intercept'] = re_df
        return result

    formula = f"{y_col} ~ C({tissue_column})"
    result['response_sd'] = float(np.nanstd(df[y_col].to_numpy(dtype=float)))
    if response_class == 'pearson_residual':
        result['resp_extreme_share'] = _extreme_share(df[y_col], df[tissue_column])

    # ---- Model 1: OLS with tissue only (Equation 1) ----
    print(f"  Fitting OLS: {formula}")
    model_ols = smf.ols(formula=formula, data=df).fit()

    # ---- Model 2: OLS with tissue + FOV as fixed effect (diagnostic, on request) ----
    model_ols_fov = None
    aic_ols_fov, bic_ols_fov = nan, nan
    if diagnostic_fov_ols:
        formula_fov = f"{y_col} ~ C({tissue_column}) + C({fov_col})"
        print(f"  Fitting OLS: {formula_fov}")
        model_ols_fov = smf.ols(formula=formula_fov, data=df).fit()
        aic_ols_fov, bic_ols_fov = model_ols_fov.aic, model_ols_fov.bic

    # ---- Model 3a: MELM with ML (for BIC/AIC/LRT model comparison) ----
    def _fit_melm(reml, vc=vc_formula):
        return smf.mixedlm(
            formula=formula, groups=df[group_col], data=df, re_formula='~1',
            vc_formula=vc,
        ).fit(reml=reml, **MELM_FIT_KWARGS)

    model_desc = (f"(1|{vc_column}) + (1|{vc_column}:{fov_col})" if nested
                  else f"(1|{fov_col})")
    print(f"  Fitting MELM (ML): {formula} + {model_desc}")
    model_melm_ml = _fit_melm(reml=False)

    # ---- Model 3b: MELM with REML (variance components and intercepts) ----
    print(f"  Fitting MELM (REML): {formula} + {model_desc}")
    model_melm_reml = _fit_melm(reml=True)

    # The model without the FOV term, against which the FOV term is tested:
    # the tissue-only OLS, or with nesting the model that keeps the patient.
    if nested:
        print(f"  Fitting MELM (ML) without FOV: {formula} + (1|{vc_column})")
        model_no_fov = _fit_melm(reml=False, vc=None)
    else:
        model_no_fov = model_ols

    converged_ml = bool(model_melm_ml.converged)
    converged_reml = bool(model_melm_reml.converged)
    if not (converged_ml and converged_reml):
        print(f"  WARNING: the optimizer did not converge "
              f"(ML: {converged_ml}, REML: {converged_reml}); the statistics "
              f"are kept and the row is flagged.")
    result['fit_status'] = (FIT_STATUS_FITTED if converged_ml and converged_reml
                            else FIT_STATUS_NOT_CONVERGED)

    # ---- AIC and BIC from the ML fit (for model comparison) ----
    # OLS.aic and OLS.bic count the mean parameters only, MixedLM counts the
    # residual variance too: dk_params=1 puts both criteria on one convention,
    # so that delta_bic = Lambda - log(n_cells).
    if nested:
        aic_ols, bic_ols = model_no_fov.aic, model_no_fov.bic
    else:
        aic_ols = model_ols.info_criteria('aic', dk_params=1)
        bic_ols = model_ols.info_criteria('bic', dk_params=1)
    aic_melm, bic_melm = model_melm_ml.aic, model_melm_ml.bic

    print(f"  Without FOV:      AIC = {aic_ols:.1f}, BIC = {bic_ols:.1f}")
    if diagnostic_fov_ols:
        print(f"  OLS (tissue+FOV): AIC = {aic_ols_fov:.1f}, BIC = {bic_ols_fov:.1f}")
    print(f"  MELM ML:          AIC = {aic_melm:.1f}, BIC = {bic_melm:.1f}")

    # ---- LRT p-value: without FOV vs MELM-ML (Equation 3) ----
    # One variance component, the FOV's, is tested in both designs.
    lr_stat = 2 * (model_melm_ml.llf - model_no_fov.llf)
    p_value = lrt_pvalue(model_no_fov, model_melm_ml, n_vc=1)
    print(f"  LRT statistic = {lr_stat:.6g}, p-value (FOV variance): {p_value:.4e}")

    # ---- Random intercepts from the REML fit (Equation 4) ----
    re_df = _fov_random_effects(model_melm_reml, vc_column if nested else None)
    if response_class == 'library_size':
        re_df['relative_bias'] = np.exp(re_df['random_intercept']) - 1
    else:
        re_df['relative_bias'] = nan
    re_df = _finish_intercepts(re_df)

    # ---- Variance estimates from both fits ----
    # tau^2 is always the FOV variance; with nesting it is the variance of the
    # FOV component and the group variance is the patient's.
    var_vc_reml = nan
    if nested:
        var_hat_ml = float(model_melm_ml.vcomp[0])
        var_hat_reml = float(model_melm_reml.vcomp[0])
        var_vc_reml = float(model_melm_reml.cov_re.iloc[0, 0])
    else:
        var_hat_ml = float(model_melm_ml.cov_re.iloc[0, 0])
        var_hat_reml = float(model_melm_reml.cov_re.iloc[0, 0])
    sigma2_ml = float(model_melm_ml.scale)
    sigma2_reml = float(model_melm_reml.scale)

    # FOV variance share (intraclass correlation). Nested: the core share,
    # with the patient share beside it.
    icc_patient_reml = nan
    if nested:
        total = var_hat_reml + var_vc_reml + sigma2_reml
        icc_reml = var_hat_reml / total
        icc_patient_reml = var_vc_reml / total
    else:
        icc_reml = var_hat_reml / (var_hat_reml + sigma2_reml)
    tau2_at_boundary = bool(var_hat_reml < BOUNDARY_TAU2_FRACTION * sigma2_reml)

    # Shrinkage of the random intercept of FOV j towards zero:
    # n_j tau2 / (n_j tau2 + sigma2), n_j the cells of the FOV in the model.
    # Nested: the same formula with the FOV component, an approximation that
    # ignores the patient intercept estimated jointly with it.
    n_j = re_df['n_cells'].astype(float)
    re_df['shrinkage'] = n_j * var_hat_reml / (n_j * var_hat_reml + sigma2_reml)
    shrinkage_factor = float(np.nanmedian(re_df['shrinkage'].to_numpy(dtype=float)))

    print(f"  Var(tau_fov^2) ML   = {var_hat_ml:.6g}")
    print(f"  Var(tau_fov^2) REML = {var_hat_reml:.6g}")
    print(f"  sigma^2 REML        = {sigma2_reml:.6g}")
    print(f"  FOV variance share  = {icc_reml:.6f}")
    if nested:
        print(f"  Var({vc_column}) REML = {var_vc_reml:.6g} "
              f"(share {icc_patient_reml:.6f})")

    result.update({
        'aic_no_fov': aic_ols, 'bic_no_fov': bic_ols,
        'aic_with_fov': aic_ols_fov, 'bic_with_fov': bic_ols_fov,
        'aic_melm': aic_melm, 'bic_melm': bic_melm,
        'delta_bic': bic_ols - bic_melm,
        'lrt_pvalue': p_value,
        'lrt_statistic': max(float(lr_stat), 0.0),
        'var_random_intercept_ml': var_hat_ml,
        'var_random_intercept_reml': var_hat_reml,
        'var_vc_reml': var_vc_reml,
        'converged_ml': converged_ml, 'converged_reml': converged_reml,
        'sigma2_ml': sigma2_ml, 'sigma2_reml': sigma2_reml,
        'icc_reml': icc_reml, 'icc_patient_reml': icc_patient_reml,
        'tau2_at_boundary': tau2_at_boundary,
        'shrinkage_factor': shrinkage_factor,
    })

    # ---- Model entries of the result: light by default ----
    if save_models == 'full':
        result.update({'model_no_fov': model_no_fov,
                       'model_with_fov': model_ols_fov,
                       'mixedlm_model_ml': model_melm_ml,
                       'mixedlm_model_reml': model_melm_reml})
    else:
        result.update({'model_no_fov': _light_model(model_no_fov),
                       'model_with_fov': _light_model(model_ols_fov),
                       'mixedlm_model_ml': _light_model(model_melm_ml),
                       'mixedlm_model_reml': _light_model(model_melm_reml)})
        del model_ols, model_ols_fov, model_melm_ml, model_melm_reml, model_no_fov
        gc.collect()

    # ---- Cluster bootstrap: interval of tau^2 and of the share ----
    if n_boot_ci and n_boot_ci > 0:
        print(f"  Computing bootstrap CI for tau^2 ({n_boot_ci} iterations)...")
    else:
        print("  n_boot_ci = 0: preview mode, no bootstrap interval")
    boot = bootstrap_var_ci(
        df.drop(columns=['_pos']), formula, group_col, n_boot=n_boot_ci,
        alpha=0.05, seed=42, n_jobs=n_jobs, scheme=ci_scheme,
        vc_formula=vc_formula, nested_col=fov_col if nested else None,
    )
    result['bootstrap_draws'] = boot.pop('draws')
    result.update(boot)
    result['ci_method'] = (f'bootstrap_{ci_scheme}'
                           if n_boot_ci and n_boot_ci > 0 else 'none')
    if result['ci_method'] != 'none':
        print(f"  Bootstrap CI tau^2 = [{result['var_ci_lower']:.6g}, "
              f"{result['var_ci_upper']:.6g}], share = "
              f"[{result['icc_ci_lower']:.6f}, {result['icc_ci_upper']:.6f}] "
              f"({result['n_boot_ok']} draws, {result['n_boot_failed']} failed)")

    # ---- Drift regression: REML intercepts u_j against the FOV index ----
    # The FOV index (rank of the FOV among the FOVs sorted by identifier, or
    # by the order given) is the primary axis; the identifier itself is
    # reported as a second set of columns.
    if fov_order is None:
        re_sorted = re_df.sort_values('fov')
        axis_rank = np.arange(len(re_sorted), dtype=float)
    else:
        re_sorted = re_df.sort_values('fov_index')
        axis_rank = re_sorted['fov_index'].to_numpy(dtype=float)
    intercepts = re_sorted['random_intercept'].to_numpy(dtype=float)
    axis_id = re_sorted['fov'].to_numpy(dtype=float)

    finite = np.isfinite(intercepts)
    n_nonfinite = int((~finite).sum())
    if n_nonfinite:
        print(f"  WARNING: {n_nonfinite} non-finite random intercepts excluded "
              f"from the drift regression")

    def _drift(x):
        m = finite & np.isfinite(x)
        if m.sum() <= 2 or np.std(intercepts[m]) == 0 or np.std(x[m]) == 0:
            return (nan,) * 4
        res = linregress(x[m], intercepts[m])
        return res.rvalue, res.pvalue, res.slope, res.stderr

    drift_r, drift_p, drift_slope, drift_se = _drift(axis_rank)
    drift_r_id, drift_p_id, drift_slope_id, drift_se_id = _drift(axis_id)

    # End-to-end bias shift: the fitted difference between the last and the
    # first FOV, as a relative change of library size. Not formed on a
    # residual response.
    bias_shift_pct = nan
    if response_class == 'library_size' and np.isfinite(drift_slope):
        bias_shift_pct = float(100.0 * (np.exp((n_fov - 1) * abs(drift_slope)) - 1.0))

    drift_note = ''
    if nested and var_hat_reml > 0 and \
            var_vc_reml / var_hat_reml > DRIFT_NOTE_PATIENT_FRACTION:
        drift_note = DRIFT_NOTE_TEXT

    print(f"  Drift (FOV index, on u_j): r = {drift_r:.4f}, "
          f"p = {drift_p:.4e}, slope = {drift_slope:.6g} +/- {drift_se:.3g}")
    if response_class == 'library_size':
        print(f"  End-to-end bias shift over {n_fov} FOVs = {bias_shift_pct:.2f} %")

    result.update({
        'drift_pearson_r': drift_r, 'drift_pearson_p': drift_p,
        'drift_slope': drift_slope, 'drift_slope_se': drift_se,
        'drift_pearson_r_fovid': drift_r_id, 'drift_pearson_p_fovid': drift_p_id,
        'drift_slope_fovid': drift_slope_id, 'drift_slope_se_fovid': drift_se_id,
        'n_nonfinite_intercepts': n_nonfinite,
        'bias_shift_pct': bias_shift_pct,
        'drift_note': drift_note,
    })
    re_df['fit_status'] = result['fit_status']
    result['random_effects_mixedlm_model_random_intercept'] = re_df
    return result


def _checkpoint_reusable(row, code_version, n_boot_ci, ci_scheme, vc_column,
                         fixed_effect_column):
    """
    Whether a per-layer checkpoint can stand in for a recomputation: it was
    written by the running code version, with the same number of bootstrap
    draws, the same resampling scheme, the same nesting column and the same
    fixed effect. Returns (reusable, reason).

    The version stamp alone would let a preview without intervals
    (n_boot_ci = 0), or a run with another design, pass for the run that is
    asked for.
    """
    def text(value):
        return '' if value is None or (isinstance(value, float) and np.isnan(value)) \
            else str(value)

    version = row.get('code_version')
    if not isinstance(version, str) or version != code_version:
        return False, f"code version {version!r}, not {code_version!r}"
    try:
        boot = int(float(row.get('n_boot_ci')))
    except (TypeError, ValueError):
        return False, "no n_boot_ci in the checkpoint"
    if boot != int(n_boot_ci):
        return False, f"n_boot_ci {boot}, not {int(n_boot_ci)}"
    if text(row.get('vc_column')) != text(vc_column):
        return False, (f"vc_column {text(row.get('vc_column'))!r}, "
                       f"not {text(vc_column)!r}")
    if text(row.get('fixed_effect_column')) != text(fixed_effect_column):
        return False, (f"fixed effect {text(row.get('fixed_effect_column'))!r}, "
                       f"not {text(fixed_effect_column)!r}")
    method = text(row.get('ci_method'))
    if method.startswith('bootstrap_') and method != f'bootstrap_{ci_scheme}':
        return False, f"interval {method}, not bootstrap_{ci_scheme}"
    return True, ''


def _same_fov_index(intercepts, fov_order):
    """
    Whether an intercepts table was written with the FOV index in use: no
    fov_index column without a FOV order, and with one the rank of its FOVs in
    that order.
    """
    if fov_order is None:
        return 'fov_index' not in intercepts.columns
    if 'fov_index' not in intercepts.columns:
        return False
    try:
        expected = intercepts['fov'].map(fov_index_of(intercepts['fov'], fov_order))
    except ValueError:
        return False
    return bool((expected.to_numpy() == intercepts['fov_index'].to_numpy()).all())


# Entries of the result dictionary that are objects, not columns of the row.
NON_SCALAR_KEYS = (
    'model_no_fov', 'model_with_fov', 'mixedlm_model_ml', 'mixedlm_model_reml',
    'random_effects_mixedlm_model_random_intercept', 'bootstrap_draws',
)


def _summary_row(result):
    """The summary row of a layer: every scalar entry of its result."""
    return {k: v for k, v in result.items()
            if k not in NON_SCALAR_KEYS and (np.isscalar(v) or v is None)}


def _fov_random_effects(model, vc_column=None):
    """
    Per-FOV random intercepts from a fitted MixedLM.

    Without nesting each group is a FOV. With nesting each group is a level of
    vc_column; its FOVs are the variance-component entries, named
    'fov[C(fov_complete)[FOV12]]', and the group's own intercept is carried
    alongside each of its FOVs.
    """
    rows = []
    for group, eff in model.random_effects.items():
        if vc_column is None:
            rows.append({'fov': group, 'random_intercept': eff['Group']})
            continue
        for name, value in eff.items():
            if name == 'Group':
                continue
            rows.append({
                'fov': name.rsplit('[', 1)[1].rstrip(']'),
                'random_intercept': value,
                vc_column: group,
                f'{vc_column}_intercept': eff['Group'],
            })
    re_df = pd.DataFrame(rows)
    re_df['fov'] = re_df['fov'].str.replace('FOV', '').astype(int)
    return re_df


# ============================================================================
# FOV and tissue summaries for reporting
# ============================================================================

def compute_fov_and_tissue_summaries(sd_obj, dataset_name,
                                     tissue_column='tissue_annotations',
                                     fov_column='fov', fov_order=None):
    """
    Compute per-FOV mean library size (with spatial coordinates) and
    per-tissue-region mean library size from the raw count matrix.

    These summaries are computed once on the unnormalized data and
    used to generate the rasterized FOV heatmap and the tissue region
    barplot in the HTML report.

    Parameters
    ----------
    sd_obj : spatialdata.SpatialData
        SpatialData object with raw counts in .X of the 'filtered' table.
    dataset_name : str
        Dataset name for labeling output rows.
    tissue_column : str, optional
        Column name for tissue region annotations (default 'tissue_annotations').
    fov_column : str, optional
        Column name for FOV identifier (default 'fov').
    fov_order : pd.Series, optional
        Order of each FOV (read_fov_order); adds the column fov_index.

    Returns
    -------
    tuple of (pd.DataFrame, pd.DataFrame)
        fov_summary : DataFrame with columns [fov, mean_ls, n_cells,
                      fov_center_x_um, fov_center_y_um, dataset].
        tissue_ls   : DataFrame with columns [tissue_region, mean_ls,
                      std_ls, n_cells, dataset]. Empty if tissue_column
                      is not present in obs.
    """
    adata = sd_obj.tables['filtered']

    # Compute raw library sizes from the unprocessed count matrix
    raw_ls = calculate_library_size(adata.X)
    adata.obs['raw_library_size'] = raw_ls

    # ---- Per-FOV mean library size with spatial coordinates ----
    fov_stats = (
        adata.obs
        .groupby(fov_column, observed=True)
        .agg(
            mean_ls=('raw_library_size', 'mean'),
            n_cells=('raw_library_size', 'count'),
        )
        .reset_index()
    )

    # Add FOV center coordinates if available (present for CosMx natively,
    # added by rasterize_fov_grid for Xenium/MERSCOPE)
    for coord_col in ['fov_center_x_um', 'fov_center_y_um']:
        if coord_col in adata.obs.columns:
            fov_coords = (
                adata.obs[[fov_column, coord_col]]
                .drop_duplicates()
            )
            fov_stats = fov_stats.merge(fov_coords, on=fov_column, how='left')

    fov_stats['dataset'] = dataset_name
    if fov_order is not None:
        fov_stats.insert(1, 'fov_index', fov_stats[fov_column].astype(int).map(
            fov_index_of(fov_stats[fov_column], fov_order)).astype(int))

    print(f"  FOV summary: {len(fov_stats)} FOVs, "
          f"mean LS range = [{fov_stats['mean_ls'].min():.1f}, {fov_stats['mean_ls'].max():.1f}]")

    # ---- Per-tissue-region mean library size ----
    tissue_ls = pd.DataFrame()
    if tissue_column in adata.obs.columns:
        tissue_ls = (
            adata.obs
            .groupby(tissue_column, observed=True)
            .agg(
                mean_ls=('raw_library_size', 'mean'),
                std_ls=('raw_library_size', 'std'),
                n_cells=('raw_library_size', 'count'),
            )
            .reset_index()
            .rename(columns={tissue_column: 'tissue_region'})
            .sort_values('mean_ls', ascending=False)
        )
        tissue_ls['dataset'] = dataset_name

        print(f"  Tissue summary: {len(tissue_ls)} regions")
        for _, row in tissue_ls.iterrows():
            print(f"    {row['tissue_region']}: mean={row['mean_ls']:.1f}, "
                  f"std={row['std_ls']:.1f}, n={row['n_cells']}")
    else:
        print(f"  Warning: tissue column '{tissue_column}' not found in obs, "
              f"skipping tissue summary.")

    return fov_stats, tissue_ls


# ============================================================================
# Perpendicular FOV drift comparison
# ============================================================================

def compute_drift_comparison(sd_obj, dataset_name, technology,
                             tissue_column='tissue_annotations',
                             use_log=True, fov_order=None):
    """
    Compute the FOV signal drift for both the default (row-primary) and
    perpendicular (col-primary) FOV orderings on the raw count data.

    This is only meaningful for rasterized platforms (Xenium, MERSCOPE)
    where the 'fov_perp' column is present in the metadata. For CosMx
    (native FOVs), returns None.

    The function fits a MELM with random intercept for each FOV ordering,
    extracts the per-FOV random intercepts, and computes the drift
    regression (relative bias vs FOV acquisition index).

    Parameters
    ----------
    sd_obj : spatialdata.SpatialData
        SpatialData object with raw counts and FOV columns in obs.
    dataset_name : str
        Dataset name for labeling.
    technology : str
        iST platform name.
    tissue_column : str, optional
        Column name for tissue region annotations.
    use_log : bool, optional
        Whether to log-transform library sizes.
    fov_order : pd.Series, optional
        Order of each FOV of the default ordering (read_fov_order). Its rank
        is then the FOV index of that ordering and both intercepts tables
        carry the column fov_index.

    Returns
    -------
    dict or None
        Dictionary with keys 'row' and 'col', each containing:
          - 'random_intercepts': pd.DataFrame with per-FOV intercepts
          - 'drift_r', 'drift_p', 'drift_slope': drift statistics
          - 'fov_centers': pd.DataFrame with FOV spatial coordinates
        Returns None if 'fov_perp' is not in obs.
    """
    adata = sd_obj.tables['filtered']

    if 'fov_perp' not in adata.obs.columns:
        print("  No perpendicular FOV column found (native FOVs). Skipping drift comparison.")
        return None

    print(f"\n{'='*60}")
    print("Computing drift comparison: row-primary vs col-primary FOV ordering")
    print(f"{'='*60}")

    raw_ls = calculate_library_size(adata.X)
    adata.obs['library_size'] = raw_ls
    adata.obs['log_LS'] = np.log1p(raw_ls)

    y_col = 'log_LS' if use_log else 'library_size'
    results = {}

    for fov_col, label in [('fov', 'row'), ('fov_perp', 'col')]:
        print(f"\n  --- {label}-primary scan (column: {fov_col}) ---")

        df = adata.obs[[y_col, tissue_column, fov_col]].copy()
        df.dropna(inplace=True)
        df[tissue_column] = df[tissue_column].astype('category')
        df[fov_col] = df[fov_col].astype('int')
        df['fov_str'] = 'FOV' + df[fov_col].astype(str)
        formula = f"{y_col} ~ C({tissue_column})"

        # Fit ML for BIC comparison
        model_ml = smf.mixedlm(
            formula=formula, groups=df['fov_str'], data=df, re_formula='~1'
        ).fit(reml=False, **MELM_FIT_KWARGS)

        # Fit REML for unbiased intercept extraction
        model_reml = smf.mixedlm(
            formula=formula, groups=df['fov_str'], data=df, re_formula='~1'
        ).fit(reml=True, **MELM_FIT_KWARGS)

        # Extract random intercepts from REML fit
        re_df = pd.DataFrame(model_reml.random_effects).T.reset_index()
        re_df = re_df.rename(columns={'index': 'fov', 'Group': 'random_intercept'})
        re_df['fov'] = re_df['fov'].str.replace('FOV', '').astype(int)
        re_df['relative_bias'] = np.exp(re_df['random_intercept']) - 1
        re_df['scan_direction'] = label
        re_df['dataset'] = dataset_name

        # Drift regression on REML intercepts
        if fov_order is None:
            re_sorted = re_df.sort_values('fov')
            fov_idx = np.arange(len(re_sorted))
        else:
            re_df.insert(1, 'fov_index', re_df['fov'].map(fov_index_of(
                re_df['fov'], fov_order if fov_col == 'fov' else None)).astype(int))
            re_sorted = re_df.sort_values('fov_index')
            fov_idx = re_sorted['fov_index'].to_numpy()
        bias = re_sorted['relative_bias'].values

        if len(fov_idx) > 2 and np.std(bias) > 0:
            drift_r, drift_p = pearsonr(fov_idx, bias)
            from sklearn.linear_model import LinearRegression
            lr = LinearRegression().fit(fov_idx.reshape(-1, 1), bias)
            drift_slope = lr.coef_[0]
        else:
            drift_r, drift_p, drift_slope = np.nan, np.nan, np.nan

        print(f"    MELM ML BIC  = {model_ml.bic:.1f}")
        print(f"    MELM REML var = {model_reml.cov_re.iloc[0, 0]:.6f}")
        print(f"    Drift: r = {drift_r:.4f}, p = {drift_p:.4e}, slope = {drift_slope:.6f}")

        # Collect FOV center coordinates for the spatial schematic
        center_x_col = 'fov_center_x_um' if fov_col == 'fov' else 'fov_perp_center_x_um'
        center_y_col = 'fov_center_y_um' if fov_col == 'fov' else 'fov_perp_center_y_um'

        fov_centers = pd.DataFrame()
        if center_x_col in adata.obs.columns and center_y_col in adata.obs.columns:
            fov_centers = (
                adata.obs[[fov_col, center_x_col, center_y_col]]
                .drop_duplicates()
                .rename(columns={fov_col: 'fov',
                                 center_x_col: 'fov_center_x_um',
                                 center_y_col: 'fov_center_y_um'})
                .sort_values('fov')
            )

        results[label] = {
            'random_intercepts': re_df,
            'drift_r': drift_r,
            'drift_p': drift_p,
            'drift_slope': drift_slope,
            'fov_centers': fov_centers,
            'melm_bic': model_ml.bic,
        }

    return results


# ============================================================================
# Per-FOV quality-control signals
# ============================================================================
# An optional diagnostic of the stage: beside the library size, the signals a
# run records per cell (negative-probe and system-probe counts, intensity
# columns, cell area) and per FOV (cell density, transcript assignment
# fraction) are tested for a FOV effect, for a drift along the FOV index and
# for a FOV effect shared with library size.

# Response of each per-cell signal: log(1 + c) for counts and intensities,
# log(a) for the area.
SIGNAL_TRANSFORMS = {'negative': 'log1p', 'system': 'log1p',
                     'intensity': 'log1p', 'area': 'log'}
# Key of params.fovSignals that names the column of each signal.
SIGNAL_CONFIG_KEYS = {'negative': 'negativeColumn', 'system': 'systemColumn',
                      'area': 'areaColumn', 'intensity': 'intensityColumns'}
# Cell identifiers of a transcript table that mark an unassigned transcript.
UNASSIGNED_CELL_VALUES = ('', '0', '-1', 'UNASSIGNED')
COMPOSITION_PREFIX = 'tissue_frac['
SIGNAL_STATUS_FITTED = 'fitted'
SIGNAL_STATUS_NOT_AVAILABLE = 'not_available'
SIGNAL_STATUS_NOT_ESTIMABLE = 'not_estimable'


def _signal_warning(text):
    print(f"  WARNING: fovSignals: {text}")


def resolve_signal_columns(obs_columns, negative_column='', system_column='',
                           area_column='', intensity_columns=()):
    """
    The per-cell signals to fit, one entry per signal with a column in obs:
    a list of dicts with signal, column and transform.

    A signal whose key is empty, or whose column is not in obs, is left out
    with a warning that names the signal and the key of params.fovSignals to
    set. An empty intensity list gives the same warning for the intensity
    signal. Never an error.
    """
    obs_columns = set(obs_columns)
    signals = []
    for signal, column in (('negative', negative_column),
                           ('system', system_column)):
        key = SIGNAL_CONFIG_KEYS[signal]
        if not column:
            _signal_warning(f"no column for the {signal} signal "
                            f"(set params.fovSignals.{key}); skipped")
        elif column not in obs_columns:
            _signal_warning(f"column '{column}' of the {signal} signal is not "
                            f"in obs (params.fovSignals.{key}); skipped")
        else:
            signals.append({'signal': signal, 'column': column,
                            'transform': SIGNAL_TRANSFORMS[signal]})
    intensity_columns = [c for c in (intensity_columns or []) if c]
    if not intensity_columns:
        _signal_warning("no column for the intensity signal "
                        "(set params.fovSignals.intensityColumns); skipped")
    for column in intensity_columns:
        if column not in obs_columns:
            _signal_warning(f"column '{column}' of the intensity signal is not "
                            f"in obs (params.fovSignals.intensityColumns); skipped")
        else:
            signals.append({'signal': f'intensity_{column}', 'column': column,
                            'transform': SIGNAL_TRANSFORMS['intensity']})
    if not area_column:
        _signal_warning("no column for the area signal "
                        "(set params.fovSignals.areaColumn); skipped")
    elif area_column not in obs_columns:
        _signal_warning(f"column '{area_column}' of the area signal is not in "
                        f"obs (params.fovSignals.areaColumn); skipped")
    else:
        signals.append({'signal': 'area', 'column': area_column,
                        'transform': SIGNAL_TRANSFORMS['area']})
    return signals


def _blank_to_missing(labels):
    """A blank label is a missing label, as in the per-layer evaluation."""
    if pd.api.types.is_numeric_dtype(labels):
        return labels
    return labels.astype(object).where(labels.astype(str).str.strip() != '', np.nan)


def _transform_signal(values, transform):
    values = pd.to_numeric(pd.Series(np.asarray(values)), errors='coerce').to_numpy(dtype=float)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.log1p(values) if transform == 'log1p' else np.log(values)


def bh_adjust(p):
    """Benjamini-Hochberg adjusted p values; NaN stays NaN and is outside the family."""
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return out
    order = np.argsort(p[ok])
    ranked = p[ok][order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adjusted = np.empty(m)
    adjusted[order] = np.minimum(ranked, 1.0)
    out[ok] = adjusted
    return out


def signal_drift(series, fov_order=None):
    """
    Ordinary least-squares regression of a per-FOV series on the FOV index
    (fov_index_of: the rank of the FOV among those of the series, by
    identifier or by fov_order) and on the identifier itself. series is
    indexed by the FOV identifier. Returns the eight drift columns.
    """
    from scipy.stats import linregress

    series = series.sort_index()
    ident = series.index.to_numpy(dtype=float)
    rank = fov_index_of(series.index, fov_order).reindex(
        series.index.astype(int)).to_numpy(dtype=float)
    values = series.to_numpy(dtype=float)
    out = {}
    for suffix, x in (('', rank), ('_fovid', ident)):
        m = np.isfinite(values) & np.isfinite(x)
        if m.sum() <= 2 or np.std(values[m]) == 0 or np.std(x[m]) == 0:
            stats = (np.nan,) * 4
        else:
            res = linregress(x[m], values[m])
            stats = (res.rvalue, res.pvalue, res.slope, res.stderr)
        out.update({f'drift_pearson_r{suffix}': stats[0],
                    f'drift_pearson_p{suffix}': stats[1],
                    f'drift_slope{suffix}': stats[2],
                    f'drift_slope_se{suffix}': stats[3]})
    return out


def fit_signal_melm(frame, tissue_column='tissue_annotations', fov_column='fov',
                    vc_column=None, fit_kwargs=None):
    """
    The mixed model of the stage with a per-cell signal as the response:
    frame['y'] on the fixed effect tissue_column with a FOV random intercept
    (FOVs nested in vc_column when given), fitted with ML (likelihood-ratio
    test, delta BIC) and REML (variance components, per-FOV intercepts). No
    bootstrap.

    Cells without a label, a FOV or a finite response are left out. Returns
    (row, intercepts): the statistics of the fit and the REML intercepts as a
    Series indexed by the FOV identifier, or None when the signal has no
    variance or fewer than three FOVs (status not_available).
    """
    fit_kwargs = MELM_FIT_KWARGS if fit_kwargs is None else fit_kwargs
    nested = bool(vc_column and vc_column in frame.columns)
    d = pd.DataFrame({'y': pd.to_numeric(frame['y'], errors='coerce').to_numpy(dtype=float),
                      'tissue': _blank_to_missing(frame[tissue_column]).to_numpy(),
                      'fov': frame[fov_column].to_numpy()})
    if nested:
        d['vc'] = _blank_to_missing(frame[vc_column]).to_numpy()
    d['y'] = d['y'].replace([np.inf, -np.inf], np.nan)
    d = d.dropna().copy()
    row = {'n_cells': int(len(d)), 'n_fov': int(d['fov'].nunique()),
           'n_tissue_levels': int(d['tissue'].nunique())}
    if len(d) == 0 or d['y'].std() == 0 or row['n_fov'] < 3:
        row['status'] = SIGNAL_STATUS_NOT_AVAILABLE
        return row, None
    d['tissue'] = d['tissue'].astype(str).astype('category')
    d['fov'] = d['fov'].astype(int)
    d['fov_complete'] = 'FOV' + d['fov'].astype(str)
    formula = 'y ~ C(tissue)' if row['n_tissue_levels'] > 1 else 'y ~ 1'
    if nested:
        d['vc'] = d['vc'].astype(str).astype('category')
        if (d.groupby('fov_complete')['vc'].nunique() > 1).any():
            raise ValueError(f"FOVs must be nested in '{vc_column}'")
        group_col, vc_formula = 'vc', {'fov': '0 + C(fov_complete)'}
    else:
        group_col, vc_formula = 'fov_complete', None

    def _fit(reml, vc=vc_formula):
        return smf.mixedlm(formula=formula, groups=d[group_col], data=d,
                           re_formula='~1', vc_formula=vc).fit(reml=reml, **fit_kwargs)

    ols = smf.ols(formula=formula, data=d).fit()
    ml = _fit(reml=False)
    reml = _fit(reml=True)
    if nested:
        no_fov = _fit(reml=False, vc=None)
        bic_no_fov = no_fov.bic
        tau2 = float(reml.vcomp[0])
    else:
        no_fov = ols
        bic_no_fov = ols.info_criteria('bic', dk_params=1)
        tau2 = float(reml.cov_re.iloc[0, 0])
    row.update({
        'status': SIGNAL_STATUS_FITTED,
        'var_random_intercept_reml': tau2,
        'sigma2_reml': float(reml.scale),
        'lrt_statistic': max(float(2 * (ml.llf - no_fov.llf)), 0.0),
        'lrt_pvalue': lrt_pvalue(no_fov, ml, n_vc=1),
        'delta_bic': float(bic_no_fov - ml.bic),
        'converged_ml': bool(ml.converged),
        'converged_reml': bool(reml.converged),
    })
    re_df = _fov_random_effects(reml, 'vc' if nested else None)
    intercepts = pd.Series(re_df['random_intercept'].to_numpy(dtype=float),
                           index=re_df['fov'].to_numpy()).sort_index()
    return row, intercepts


def _residualize(y, X):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


def fit_fov_level_signal(table, z_column, library_intercepts=None, fov_order=None):
    """
    Drift of a signal that exists per FOV (cell density, assignment
    fraction): ordinary least squares of z on the FOV index with the tissue
    composition of the FOV as covariates, the most frequent tissue level left
    out as the reference. Fitted only with at least K + 3 FOVs for K tissue
    levels; otherwise the row carries the status not_estimable.

    The drift is the coefficient of the FOV index with its standard error
    and p value, and the partial correlation of z with the index given the
    composition. The cross-signal readout is the partial correlation of z
    with library_intercepts (per-FOV, indexed by FOV) given the composition.
    Returns (row, series): the series is the residual of z on the composition.
    """
    import statsmodels.api as sm
    from scipy.stats import t as t_dist

    comp = [c for c in table.columns if c.startswith(COMPOSITION_PREFIX)]
    d = table[['fov', z_column] + comp].replace([np.inf, -np.inf], np.nan)
    d = d.dropna(subset=[z_column]).copy()
    if comp:
        d = d[d[comp].notna().all(axis=1)]
    comp = [c for c in comp if d[c].abs().sum() > 0]
    k = len(comp)
    row = {'n_cells': np.nan, 'n_fov': int(len(d)), 'n_tissue_levels': k}
    if len(d) == 0 or d[z_column].std() == 0:
        row['status'] = SIGNAL_STATUS_NOT_AVAILABLE
        return row, None
    if len(d) < k + 3:
        row['status'] = SIGNAL_STATUS_NOT_ESTIMABLE
        row['note'] = f"{len(d)} FOVs for {k} tissue levels: fewer than K + 3"
        return row, None
    d = d.sort_values('fov')
    reference = max(comp, key=lambda c: d[c].sum()) if comp else None
    covariates = [c for c in comp if c != reference]
    fovs = d['fov'].astype(int).to_numpy()
    rank = fov_index_of(fovs, fov_order).reindex(fovs).to_numpy(dtype=float)
    ident = fovs.astype(float)
    z = d[z_column].to_numpy(dtype=float)
    C = np.column_stack([np.ones(len(d))] + [d[c].to_numpy(dtype=float) for c in covariates])
    X = np.column_stack([C[:, :1], rank, C[:, 1:]])
    if np.linalg.matrix_rank(X) < X.shape[1]:
        row['status'] = SIGNAL_STATUS_NOT_ESTIMABLE
        row['note'] = ('the composition covariates are collinear with the '
                       'FOV index or with each other')
        return row, None
    res = sm.OLS(z, X).fit()
    z_res = _residualize(z, C)
    row.update({
        'status': SIGNAL_STATUS_FITTED,
        'drift_pearson_r': float(np.corrcoef(z_res, _residualize(rank, C))[0, 1]),
        'drift_pearson_p': float(res.pvalues[1]),
        'drift_slope': float(res.params[1]),
        'drift_slope_se': float(res.bse[1]),
        'note': (f"reference tissue level {reference[len(COMPOSITION_PREFIX):-1]}"
                 if reference else ''),
    })
    Xi = np.column_stack([C[:, :1], ident, C[:, 1:]])
    if np.linalg.matrix_rank(Xi) == Xi.shape[1]:
        res_id = sm.OLS(z, Xi).fit()
        row.update({
            'drift_pearson_r_fovid': float(np.corrcoef(z_res, _residualize(ident, C))[0, 1]),
            'drift_pearson_p_fovid': float(res_id.pvalues[1]),
            'drift_slope_fovid': float(res_id.params[1]),
            'drift_slope_se_fovid': float(res_id.bse[1]),
        })
    if library_intercepts is not None:
        ls = library_intercepts.reindex(fovs).to_numpy(dtype=float)
        m = np.isfinite(ls)
        if m.sum() >= k + 3:
            a, b = _residualize(z[m], C[m]), _residualize(ls[m], C[m])
            if a.std() > 0 and b.std() > 0:
                r = float(np.corrcoef(a, b)[0, 1])
                dof = int(m.sum()) - C.shape[1] - 1
                t_stat = r * np.sqrt(dof / max(1e-300, 1 - r * r))
                row.update({'cross_signal_r': r,
                            'cross_signal_p': float(2 * t_dist.sf(abs(t_stat), dof)),
                            'cross_signal_n_fov': int(m.sum())})
    return row, pd.Series(z_res, index=fovs)


def _cross_signal(intercepts, library_intercepts):
    """Pearson correlation across FOVs of a signal's intercepts with the
    library-size intercepts of the raw-count layer."""
    out = {'cross_signal_r': np.nan, 'cross_signal_p': np.nan, 'cross_signal_n_fov': 0}
    if library_intercepts is None:
        return out
    joined = pd.concat([intercepts.rename('u'), library_intercepts.rename('ls')],
                       axis=1, join='inner').dropna()
    out['cross_signal_n_fov'] = int(len(joined))
    if len(joined) <= 2 or joined['u'].std() == 0 or joined['ls'].std() == 0:
        return out
    r, p = pearsonr(joined['u'], joined['ls'])
    out.update({'cross_signal_r': float(r), 'cross_signal_p': float(p)})
    return out


def _transcript_chunks(path, columns, chunk_rows=5_000_000):
    """The requested columns of a transcript table (CSV, optionally
    compressed, or Parquet), in row chunks."""
    if path.lower().endswith(('.parquet', '.pq')):
        import pyarrow.parquet as pq
        for batch in pq.ParquetFile(path).iter_batches(batch_size=chunk_rows,
                                                       columns=columns):
            yield batch.to_pandas()
    else:
        sep = '\t' if path.lower().endswith(('.tsv', '.tsv.gz', '.txt', '.txt.gz')) else ','
        yield from pd.read_csv(path, usecols=columns, sep=sep, chunksize=chunk_rows,
                               low_memory=False)


def _as_text(values):
    if values.dtype == object and len(values) and isinstance(values.iloc[0], bytes):
        return values.str.decode('utf-8')
    return values.astype(str)


def assignment_fraction_per_fov(obs, fov_column='fov', transcript_file='',
                                transcript_fov_column='',
                                transcript_cell_column='',
                                unassigned_fraction_column=''):
    """
    Per-FOV transcript assignment fraction, as a Series indexed by the FOV
    identifier of the run, with the text that names its source; (None, '')
    when it is not configured.

    From a transcript table (one row per transcript): the rows of the FOV
    whose cell identifier is not one of UNASSIGNED_CELL_VALUES over the rows
    of the FOV. Every row of the table counts. The FOV of a row is read from
    transcript_fov_column; when obs holds a column of that name, its values
    are mapped one to one to the FOV identifiers of the run. Without a
    table, from unassigned_fraction_column of obs: one minus its mean over
    the cells of the FOV.
    """
    key = 'transcriptFile or params.fovSignals.unassignedFractionColumn'
    fovs = pd.Index(np.sort(obs[fov_column].dropna().astype(int).unique()))
    if transcript_file:
        missing = [name for name, value in (('transcriptFovColumn', transcript_fov_column),
                                            ('transcriptCellColumn', transcript_cell_column))
                   if not value]
        if missing:
            _signal_warning("the transcript table of the assignment signal needs "
                            + ' and '.join(f"params.fovSignals.{m}" for m in missing)
                            + "; skipped")
            return None, ''
        if not os.path.exists(transcript_file):
            _signal_warning(f"transcript table '{transcript_file}' of the assignment "
                            f"signal not found (params.fovSignals.transcriptFile); skipped")
            return None, ''
        to_fov = None
        if transcript_fov_column in obs.columns and transcript_fov_column != fov_column:
            pairs = obs[[transcript_fov_column, fov_column]].dropna().drop_duplicates()
            if pairs[transcript_fov_column].duplicated().any() \
                    or pairs[fov_column].duplicated().any():
                _signal_warning(f"'{transcript_fov_column}' and '{fov_column}' are not "
                                f"one to one in obs; the assignment signal is skipped")
                return None, ''
            to_fov = dict(zip(pairs[transcript_fov_column].astype(str),
                              pairs[fov_column].astype(int)))
        total, assigned = {}, {}
        for chunk in _transcript_chunks(transcript_file,
                                        [transcript_fov_column, transcript_cell_column]):
            cell = chunk[transcript_cell_column]
            if pd.api.types.is_numeric_dtype(cell):
                has_cell = (cell.notna() & (cell != 0) & (cell != -1)).to_numpy()
            else:
                text = _as_text(cell.fillna('')).str.strip()
                has_cell = (~text.str.upper().isin(UNASSIGNED_CELL_VALUES)).to_numpy()
            keys = chunk[transcript_fov_column]
            keys = keys.astype('Int64').astype(str) if pd.api.types.is_float_dtype(keys) \
                else _as_text(keys)
            counts = pd.DataFrame({'key': keys.to_numpy(), 'has_cell': has_cell}) \
                .groupby('key')['has_cell'].agg(['size', 'sum'])
            for name, (n, n_cell) in counts.iterrows():
                total[name] = total.get(name, 0) + int(n)
                assigned[name] = assigned.get(name, 0) + int(n_cell)
        rows = {}
        for name, n in total.items():
            if to_fov is not None:
                fov = to_fov.get(name)
            else:
                try:
                    fov = int(float(name))
                except ValueError:
                    fov = None
            if fov is not None and n > 0:
                rows[fov] = assigned[name] / n
        fraction = pd.Series(rows, dtype=float).reindex(fovs)
        if fraction.notna().sum() == 0:
            _signal_warning(f"no FOV of '{transcript_file}' ({transcript_fov_column}) "
                            f"matches a FOV of the run; the assignment signal is skipped")
            return None, ''
        return fraction, f'transcript table {os.path.basename(transcript_file)}'
    if unassigned_fraction_column:
        if unassigned_fraction_column not in obs.columns:
            _signal_warning(f"column '{unassigned_fraction_column}' of the assignment "
                            f"signal is not in obs "
                            f"(params.fovSignals.unassignedFractionColumn); skipped")
            return None, ''
        values = pd.to_numeric(obs[unassigned_fraction_column], errors='coerce')
        per_fov = values.groupby(obs[fov_column].astype('Int64')).mean()
        per_fov.index = per_fov.index.astype(int)
        return (1.0 - per_fov).reindex(fovs), f'obs column {unassigned_fraction_column}'
    _signal_warning(f"no transcript table and no column for the assignment signal "
                    f"(set params.fovSignals.{key}); skipped")
    return None, ''


def compute_fov_signal_table(obs, signals, tissue_column='tissue_annotations',
                             fov_column='fov', fov_order=None, assigned=None):
    """
    The per-FOV signal table: fov, fov_rank (the FOV index), n_cells (the
    cell density: the cells carrying that FOV label), the mean of each
    per-cell signal column (mean_<signal>; NaN when the column holds no
    signal on the slide), the tissue composition (tissue_frac[<level>]: the
    fraction of the labelled cells of the FOV per level of tissue_column)
    and, when assigned is given, assigned_fraction.
    """
    cells = obs[obs[fov_column].notna()]
    fov = cells[fov_column].astype(int)
    fovs = np.sort(fov.unique())
    table = pd.DataFrame({'fov': fovs})
    table['fov_rank'] = fov_index_of(fovs, fov_order).reindex(fovs).to_numpy()
    table['n_cells'] = fov.groupby(fov.to_numpy()).size().reindex(fovs).to_numpy()
    for entry in signals:
        values = pd.to_numeric(cells[entry['column']], errors='coerce')
        mean = values.groupby(fov.to_numpy()).mean().reindex(fovs).to_numpy()
        if np.nansum(np.abs(values.to_numpy(dtype=float))) == 0:
            mean = np.full(len(fovs), np.nan)
        table[f"mean_{entry['signal']}"] = mean
    tissue = _blank_to_missing(cells[tissue_column])
    labelled = tissue.notna().to_numpy()
    counts = pd.crosstab(fov.to_numpy()[labelled],
                         tissue.to_numpy()[labelled].astype(str))
    fractions = counts.div(counts.sum(axis=1), axis=0).reindex(fovs)
    for level in fractions.columns:
        table[f'{COMPOSITION_PREFIX}{level}]'] = fractions[level].to_numpy()
    if assigned is not None:
        table['assigned_fraction'] = assigned.reindex(fovs).to_numpy()
    return table


SIGNAL_SUMMARY_COLUMNS = [
    'dataset', 'technology', 'signal', 'signal_kind', 'column',
    'response_transform', 'status', 'n_cells', 'n_fov', 'n_tissue_levels',
    'var_random_intercept_reml', 'sigma2_reml', 'lrt_statistic', 'lrt_pvalue',
    'delta_bic', 'converged_ml', 'converged_reml',
    'drift_pearson_r', 'drift_pearson_p', 'drift_slope', 'drift_slope_se',
    'drift_axis', 'drift_pearson_r_fovid', 'drift_pearson_p_fovid',
    'drift_slope_fovid', 'drift_slope_se_fovid', 'drift_p_adjusted',
    'cross_signal_r', 'cross_signal_p', 'cross_signal_p_adjusted',
    'cross_signal_n_fov', 'note', 'code_version',
]


def evaluate_fov_signals(obs, dataset_name, technology, output_dir,
                         library_intercepts=None,
                         tissue_column='tissue_annotations', fov_column='fov',
                         vc_column=None, fov_order=None,
                         negative_column='', system_column='', area_column='',
                         intensity_columns=(), transcript_file='',
                         transcript_fov_column='', transcript_cell_column='',
                         unassigned_fraction_column='', code_version=None):
    """
    The per-FOV quality-control signal diagnostic of one run.

    Per-cell signals (negative-probe counts, system-probe counts, each
    intensity column, cell area): fit_signal_melm on log(1 + c), or log(a)
    for the area; the drift of the REML intercepts on the FOV index
    (signal_drift); the Pearson correlation across FOVs of those intercepts
    with library_intercepts, the REML intercepts of the raw-count layer.
    Per-FOV signals (cell density, log n; assignment fraction, logit):
    fit_fov_level_signal. The drift and the cross-signal p values are
    adjusted with Benjamini-Hochberg across the signals of the run.

    Writes {dataset}_fov_signals.csv, {dataset}_signal_drift_summary.csv and
    {dataset}_signal_intercepts.csv to output_dir and returns the summary.
    """
    print(f"\n{'='*60}")
    print("Per-FOV quality-control signals")
    print(f"{'='*60}")
    if code_version is None:
        code_version = _code_version()
    if library_intercepts is None:
        _signal_warning("no random intercepts of the raw-count layer: the "
                        "cross-signal correlation is not computed")
    signals = resolve_signal_columns(
        obs.columns, negative_column=negative_column, system_column=system_column,
        area_column=area_column, intensity_columns=intensity_columns)
    assigned, assigned_source = assignment_fraction_per_fov(
        obs, fov_column=fov_column, transcript_file=transcript_file,
        transcript_fov_column=transcript_fov_column,
        transcript_cell_column=transcript_cell_column,
        unassigned_fraction_column=unassigned_fraction_column)

    table = compute_fov_signal_table(obs, signals, tissue_column=tissue_column,
                                     fov_column=fov_column, fov_order=fov_order,
                                     assigned=assigned)
    table_path = os.path.join(output_dir, f"{dataset_name}_fov_signals.csv")
    table.to_csv(table_path, index=False)
    print(f"Saved per-FOV signal table: {table_path} ({len(table)} FOVs)")

    rows, series = [], []

    def add(signal, kind, column, transform, row, values):
        row = dict(row, dataset=dataset_name, technology=technology, signal=signal,
                   signal_kind=kind, column=column, response_transform=transform,
                   drift_axis='rank', code_version=code_version)
        if values is not None:
            if kind == 'per_cell':
                row.update(signal_drift(values, fov_order))
                row.update(_cross_signal(values, library_intercepts))
            values = values.sort_index()
            series.append(pd.DataFrame({
                'fov': values.index.to_numpy(),
                'fov_rank': fov_index_of(values.index, fov_order).reindex(
                    values.index).to_numpy(),
                'signal': signal, 'value': values.to_numpy(),
                'value_kind': ('reml_random_intercept' if kind == 'per_cell'
                               else 'residual_given_composition'),
                'dataset': dataset_name}))
        rows.append(row)
        print(f"  {signal}: {row.get('status')}, drift r = "
              f"{row.get('drift_pearson_r', np.nan):.4f}, cross-signal r = "
              f"{row.get('cross_signal_r', np.nan):.4f}")

    nested = bool(vc_column and vc_column in obs.columns)
    for entry in signals:
        raw = pd.to_numeric(obs[entry['column']], errors='coerce').to_numpy(dtype=float)
        frame = obs[[tissue_column, fov_column] + ([vc_column] if nested else [])].copy()
        frame['y'] = _transform_signal(raw, entry['transform'])
        if np.nansum(np.abs(raw)) == 0:
            frame['y'] = np.nan
        try:
            row, intercepts = fit_signal_melm(
                frame, tissue_column=tissue_column, fov_column=fov_column,
                vc_column=vc_column if nested else None)
        except Exception as exc:
            print(f"  FAILED fitting the {entry['signal']} signal: "
                  f"{type(exc).__name__}: {exc}")
            row, intercepts = {'status': f'failed: {type(exc).__name__}: {exc}'}, None
        add(entry['signal'], 'per_cell', entry['column'], entry['transform'],
            row, intercepts)

    per_fov = table.copy()
    with np.errstate(divide='ignore', invalid='ignore'):
        per_fov['z_density'] = np.log(per_fov['n_cells'].to_numpy(dtype=float))
        fov_level = [('density', 'z_density', fov_column, 'log')]
        if assigned is not None:
            e = per_fov['assigned_fraction'].to_numpy(dtype=float)
            per_fov['z_assignment'] = np.log(e / (1 - e))
            fov_level.append(('assignment', 'z_assignment', assigned_source, 'logit'))
    for signal, z_column, column, transform in fov_level:
        try:
            row, residuals = fit_fov_level_signal(per_fov, z_column,
                                                  library_intercepts, fov_order)
        except Exception as exc:
            print(f"  FAILED fitting the {signal} signal: {type(exc).__name__}: {exc}")
            row, residuals = {'status': f'failed: {type(exc).__name__}: {exc}'}, None
        if row.get('status') == SIGNAL_STATUS_NOT_ESTIMABLE:
            _signal_warning(f"the {signal} signal is not estimable ({row.get('note')})")
        add(signal, 'per_fov', column, transform, row, residuals)

    summary = pd.DataFrame(rows).reindex(columns=SIGNAL_SUMMARY_COLUMNS)
    summary['drift_p_adjusted'] = bh_adjust(summary['drift_pearson_p'])
    summary['cross_signal_p_adjusted'] = bh_adjust(summary['cross_signal_p'])
    summary_path = os.path.join(output_dir, f"{dataset_name}_signal_drift_summary.csv")
    summary.to_csv(summary_path, index=False)
    print(f"Saved signal drift summary: {summary_path} ({len(summary)} signals)")
    if series:
        intercepts_path = os.path.join(output_dir, f"{dataset_name}_signal_intercepts.csv")
        pd.concat(series, ignore_index=True).to_csv(intercepts_path, index=False)
        print(f"Saved signal intercepts: {intercepts_path}")
    return summary


# ============================================================================
# Pipeline: run batch effect evaluation across all normalization layers
# ============================================================================

def run_batch_effect_pipeline(
    zarr_path, nextflow_output, technology, tissue_annotation_path,
    output_dir, dataset_name=None, use_log=True, metadata_csv=None,
    n_jobs=None, ci_scheme="cluster",
    he_alignment_path=None, pixel_size=0.2125, n_boot_ci=200,
    vc_column=None, checkpoint_dir=None, fixed_effect_column=None,
    diagnostic_fov_ols=False, save_models='light', fov_order_path=None,
    fov_signals=None,
):
    """
    Run the full batch effect evaluation across all normalization layers.

    This function orchestrates the complete batch effect analysis:
    1. Load the SpatialData object and FOV identifiers
    2. Load tissue annotations
    3. Compute FOV and tissue summaries from raw data
    4. For each normalization layer:
       a. Load the normalized expression matrix (float64 row sums stored)
       b. Assign the layer to its response class; a constant-sum layer is
          written as not applicable without a fit
       c. Fit OLS and MELM (ML for comparison, REML for the variance
          components and the intercepts)
       d. Compute the bootstrap intervals of tau-squared and of the share
       e. Extract statistics and random intercepts
       f. Unload to free memory
    5. Save all outputs: one summary row per layer, failed layers included

    Parameters
    ----------
    zarr_path : str
        Path to the QC'd .zarr file.
    nextflow_output : str
        Path to the Nextflow output directory (containing norm/ subdirectory).
    technology : str
        iST platform name ('CosMx', 'Xenium', 'MERSCOPE').
    tissue_annotation_path : str
        Path to tissue annotation file (.csv or .geojson).
    output_dir : str
        Directory to write output files.
    dataset_name : str, optional
        Name for the dataset. If None, inferred from the zarr filename.
    use_log : bool, optional
        Accepted and ignored by the per-layer evaluation (the class of a layer
        decides its transform); still used by the row/column drift comparison.
    metadata_csv : str, optional
        Path to the enriched metadata CSV (produced by assign_fov.py).
        If provided, FOV identifiers are loaded from this file.
        If None, falls back to searching nextflow_output/norm/ for metadata.
    he_alignment_path : str, optional
        Path to 3x3 H&E-to-Xenium alignment affine CSV.
        Only used for GeoJSON annotations.
    pixel_size : float, optional
        Image pixel size in um (default 0.2125).
    n_boot_ci : int, optional
        Number of bootstrap iterations for tau-squared CI (default 200).
    vc_column : str, optional
        Column name for an additional variance component in the MELM.
    fixed_effect_column : str, optional
        obs column used as the fixed effect instead of the tissue
        annotation (e.g. 'location' for the TMA's primary, metastasis and
        normal cores).
    diagnostic_fov_ols : bool, optional
        Also fit the OLS with tissue plus FOV dummies (default False).
    save_models : {'light', 'full'}
        Content of the per-layer checkpoint pickle and of the models file.
    fov_order_path : str, optional
        CSV with the columns fov and order. The FOV index of the drift
        regression and of the tables is then the rank of the FOV in this
        order instead of the rank of its identifier; every FOV of the run
        must be listed.
    fov_signals : dict, optional
        Configuration of the per-FOV quality-control signal diagnostic: the
        keyword arguments of evaluate_fov_signals that name the columns
        (negative_column, system_column, area_column, intensity_columns,
        transcript_file, transcript_fov_column, transcript_cell_column,
        unassigned_fraction_column). None: the diagnostic does not run and
        writes nothing.
    """
    os.makedirs(output_dir, exist_ok=True)

    if dataset_name is None:
        dataset_name = os.path.basename(zarr_path).replace('.zarr', '')

    # ---- Load data ----
    print(f"\n{'='*60}")
    print(f"BISTRO Batch Effect Evaluation: {dataset_name}")
    print(f"{'='*60}")

    sd_obj = load_spatialdata(zarr_path)

    # Load FOV identifiers from the enriched metadata
    if metadata_csv is not None:
        print(f"Loading FOV from enriched metadata: {metadata_csv}")
        meta = pd.read_csv(metadata_csv, index_col=0)
        adata = sd_obj.tables['filtered']
        meta.index = meta.index.astype(str)
        adata.obs.index = adata.obs.index.astype(str)
        # Load all FOV-related columns (including perpendicular if present)
        fov_cols = [c for c in meta.columns
                    if c.startswith('fov')]
        for col in fov_cols:
            if col in meta.columns:
                adata.obs[col] = meta.loc[adata.obs.index, col].values
        print(f"  FOV loaded: {adata.obs['fov'].nunique()} unique FOVs")
        if 'fov_perp' in adata.obs.columns:
            print(f"  Perpendicular FOV loaded: {adata.obs['fov_perp'].nunique()} unique FOVs")
    else:
        load_fov_from_metadata(sd_obj, nextflow_output)

    # ---- FOV order, when given: every FOV of the run must be listed ----
    fov_order = None
    if fov_order_path:
        fov_order = read_fov_order(fov_order_path)
        run_fovs = sd_obj.tables['filtered'].obs['fov'].dropna()
        fov_index_of(run_fovs, fov_order)
        print(f"FOV order: {fov_order_path} ({run_fovs.nunique()} FOVs of the "
              f"run, {len(fov_order)} listed)")

    os.makedirs(output_dir, exist_ok=True)
    load_tissue_annotations(sd_obj, tissue_annotation_path,
                            he_alignment_path=he_alignment_path,
                            pixel_size_um=pixel_size,
                            polygon_out_path=os.path.join(
                                output_dir,
                                f"{dataset_name}_tissue_polygons.geojson"))

    tissue_column = fixed_effect_column or 'tissue_annotations'
    if tissue_column not in sd_obj.tables['filtered'].obs.columns:
        raise ValueError(f"Fixed-effect column '{tissue_column}' is not in obs")
    print(f"Fixed effect: {tissue_column}")

    # ---- Discover normalization layers ----
    norm_map = discover_norm_layers(nextflow_output)
    if not norm_map:
        print("No normalization layers found. Exiting.")
        return

    # ---- Compute FOV and tissue summaries from raw data ----
    print(f"\n{'='*60}")
    print("Computing FOV and tissue summaries from raw data...")
    print(f"{'='*60}")

    fov_summary, tissue_ls = compute_fov_and_tissue_summaries(
        sd_obj, dataset_name, fov_order=fov_order
    )

    fov_path = os.path.join(output_dir, f"{dataset_name}_fov_summary.csv")
    fov_summary.to_csv(fov_path, index=False)
    print(f"Saved FOV summary: {fov_path}")

    if not tissue_ls.empty:
        tissue_path = os.path.join(output_dir, f"{dataset_name}_tissue_ls.csv")
        tissue_ls.to_csv(tissue_path, index=False)
        print(f"Saved tissue LS: {tissue_path}")

    # ---- Save cell overview for the spatial scatter plot in the report ----
    # Subsample to max 50k cells for plotting efficiency
    adata = sd_obj.tables['filtered']
    overview_cols = []
    for xc, yc in [('x_global_um', 'y_global_um'), ('x_local_um', 'y_local_um')]:
        if xc in adata.obs.columns and yc in adata.obs.columns:
            overview_cols = [xc, yc]
            break
    if overview_cols and 'tissue_annotations' in adata.obs.columns:
        # Carry fov and library size alongside the coordinates: the report's
        # diagnostics use them to show FOV assignment and acquisition drift,
        # and to zoom on a single FOV to check that annotation labels form
        # contiguous patches rather than noise.
        extra = [c for c in ['fov'] if c in adata.obs.columns]
        cell_overview = adata.obs[overview_cols + ['tissue_annotations']
                                  + extra].copy()
        cell_overview.columns = ['x', 'y', 'tissue'] + extra
        # cell_ID, first: the obs index, the identifiers of the annotation
        # tables (their index) and of the niche label tables (their cell_ID
        # column), so that the report can map cell types and niches onto
        # these cells.
        cell_overview.insert(0, 'cell_ID', adata.obs.index.astype(str).to_numpy())

        ls_col = next((c for c in ['nCount_RNA', 'total_counts']
                       if c in adata.obs.columns), None)
        if ls_col:
            cell_overview['library_size'] = adata.obs[ls_col].values
        else:
            try:
                X = adata.X
                cell_overview['library_size'] = (
                    np.asarray(X.sum(axis=1)).ravel())
            except Exception:
                pass
        if len(cell_overview) > 50000:
            cell_overview = cell_overview.sample(n=50000, random_state=42)
        overview_path = os.path.join(output_dir, f"{dataset_name}_cell_overview.csv")
        cell_overview.to_csv(overview_path, index=False)
        print(f"Saved cell overview: {overview_path} ({len(cell_overview)} cells)")

    # ---- Compute drift comparison (row vs perpendicular) on raw data ----
    drift_comparison = compute_drift_comparison(
        sd_obj, dataset_name, technology, use_log=use_log, fov_order=fov_order
    )

    if drift_comparison is not None:
        # Save drift comparison results
        drift_rows = []
        all_drift_intercepts = []
        for direction, stats in drift_comparison.items():
            drift_rows.append({
                'dataset': dataset_name,
                'technology': technology,
                'scan_direction': direction,
                'drift_pearson_r': stats['drift_r'],
                'drift_pearson_p': stats['drift_p'],
                'drift_slope': stats['drift_slope'],
                'melm_bic': stats['melm_bic'],
            })
            all_drift_intercepts.append(stats['random_intercepts'])

            if not stats['fov_centers'].empty:
                centers_path = os.path.join(
                    output_dir,
                    f"{dataset_name}_fov_centers_{direction}.csv"
                )
                stats['fov_centers'].to_csv(centers_path, index=False)

        pd.DataFrame(drift_rows).to_csv(
            os.path.join(output_dir, f"{dataset_name}_drift_comparison.csv"),
            index=False
        )
        pd.concat(all_drift_intercepts, ignore_index=True).to_csv(
            os.path.join(output_dir, f"{dataset_name}_drift_intercepts.csv"),
            index=False
        )
        print(f"Saved drift comparison outputs")

    # ---- Set up per-layer checkpoint directory (persistent across restarts) ----
    if checkpoint_dir is None:
        checkpoint_dir = os.path.join(output_dir, 'checkpoints')
    os.makedirs(checkpoint_dir, exist_ok=True)
    print(f"Per-layer checkpoint directory: {checkpoint_dir}")

    # ---- Process each normalization layer ----
    code_version = _code_version()
    print(f"Code version: {code_version} (BATCH_EFFECT_VERSION "
          f"{BATCH_EFFECT_VERSION}); models saved: {save_models}")

    all_results = {}
    all_random_intercepts = []
    summary_rows = []

    for layer_name in sorted(norm_map.keys()):
        print(f"\n{'='*60}")
        print(f"Processing: {layer_name}")
        print(f"{'='*60}")

        ckpt_summary = os.path.join(checkpoint_dir, f"{dataset_name}_{layer_name}_summary.csv")
        ckpt_re      = os.path.join(checkpoint_dir, f"{dataset_name}_{layer_name}_random_intercepts.csv")
        ckpt_model   = os.path.join(checkpoint_dir, f"{dataset_name}_{layer_name}_model.pkl")

        # Resume: reuse a complete checkpoint only when it was written by the
        # running code version with the same settings (bootstrap draws,
        # scheme, nesting column, fixed effect, FOV index); otherwise the layer is
        # recomputed and its three checkpoint files are overwritten.
        if (os.path.exists(ckpt_summary)
                and os.path.exists(ckpt_re)
                and os.path.exists(ckpt_model)):
            try:
                ckpt_row = pd.read_csv(
                    ckpt_summary, dtype={'code_version': str}).iloc[0].to_dict()
                reusable, why = _checkpoint_reusable(
                    ckpt_row, code_version, n_boot_ci, ci_scheme, vc_column,
                    tissue_column)
                ckpt_ints = pd.read_csv(ckpt_re) if reusable else None
                if reusable and not _same_fov_index(ckpt_ints, fov_order):
                    reusable, why = False, "another FOV index"
                if reusable:
                    with open(ckpt_model, 'rb') as f:
                        ckpt_result = pickle.load(f)
                    print(f"  Checkpoint of code version {code_version} found "
                          f"for {layer_name}, loading and skipping recomputation.")
                    summary_rows.append(ckpt_row)
                    all_random_intercepts.append(ckpt_ints)
                    all_results[layer_name] = ckpt_result
                    continue
                print(f"  Checkpoint found for {layer_name} but not reused "
                      f"({why}): recomputing.")
            except Exception as e:
                print(f"  Checkpoint of {layer_name} could not be read "
                      f"({type(e).__name__}: {e}): recomputing.")

        gate = None
        try:
            # Load layer into memory (stores the float64 row sums in obs)
            load_layer_into_spatialdata(sd_obj, layer_name, norm_map)

            # Class of the layer, before any fit
            tbl = sd_obj.tables['filtered']
            gate = classify_layer_response(
                tbl.obs[f'rowsum64__{layer_name}'].to_numpy(dtype=np.float64),
                layer_name, tbl.n_obs)

            # Run evaluation
            result = evaluate_batch_effect_single_layer(
                sd_obj, layer_name, dataset_name, technology,
                use_log=use_log, n_boot_ci=n_boot_ci,
                vc_column=vc_column, n_jobs=n_jobs, ci_scheme=ci_scheme,
                tissue_column=tissue_column,
                diagnostic_fov_ols=diagnostic_fov_ols,
                save_models=save_models, gate=gate,
                code_version=code_version, fov_order=fov_order,
            )

            re_layer = result['random_effects_mixedlm_model_random_intercept']
            summary_row = _summary_row(result)

            # Write the per-layer checkpoint immediately, before moving on.
            # This is the unit of resumable work: a layer that gets here is
            # not recomputed on a restart of the same code version. Each file
            # is written under a temporary name and renamed, and the summary,
            # which carries the version stamp, goes last: a job killed half
            # way leaves no truncated file under a final name and no summary
            # of the new version beside files of an old one.
            with open(ckpt_model + '.tmp', 'wb') as f:
                pickle.dump(result, f, protocol=pickle.HIGHEST_PROTOCOL)
            os.replace(ckpt_model + '.tmp', ckpt_model)
            re_layer.to_csv(ckpt_re + '.tmp', index=False)
            os.replace(ckpt_re + '.tmp', ckpt_re)
            pd.DataFrame([summary_row]).to_csv(ckpt_summary + '.tmp', index=False)
            os.replace(ckpt_summary + '.tmp', ckpt_summary)
            print(f"  Checkpoint written for {layer_name}")

            all_results[layer_name] = result
            all_random_intercepts.append(re_layer)
            summary_rows.append(summary_row)

            # Unload to free memory
            unload_layer(sd_obj, layer_name)

        except Exception as e:
            # A failed layer keeps a row: fit_status names the error, every
            # statistic is missing and no checkpoint is written.
            print(f"FAILED processing layer {layer_name}: {type(e).__name__}: {e}")
            traceback.print_exc()
            summary_rows.append({
                'layer': layer_name, 'dataset': dataset_name,
                'technology': technology,
                'response_class': gate['response_class'] if gate else '',
                'fit_status': f'failed: {type(e).__name__}: {e}',
                'code_version': code_version,
            })
            unload_layer(sd_obj, layer_name)
            continue

    # ---- Save outputs ----
    print(f"\n{'='*60}")
    print("Saving outputs...")
    print(f"{'='*60}")

    # 1. Summary CSV: one row per layer of norm_map. The columns follow the
    #    order of a complete row, so a failed layer listed first does not
    #    reorder them.
    summary_df = pd.DataFrame(summary_rows)
    if summary_rows:
        full_cols = list(max(summary_rows, key=len).keys())
        summary_df = summary_df[full_cols + [c for c in summary_df.columns
                                             if c not in full_cols]]
    summary_path = os.path.join(output_dir, f"{dataset_name}_batch_effect_summary.csv")
    summary_df.to_csv(summary_path, index=False)
    print(f"Saved summary: {summary_path}")

    # 2. Random intercepts CSV
    if all_random_intercepts:
        re_df = pd.concat(all_random_intercepts, ignore_index=True)
        re_path = os.path.join(output_dir, f"{dataset_name}_random_intercepts.csv")
        re_df.to_csv(re_path, index=False)
        print(f"Saved random intercepts: {re_path}")

    # 3. Model pickle for downstream inspection: per layer, the result
    #    dictionary with the models as saved (light: parameter tables,
    #    cov_re, vcomp, scale, llf, converged, nobs; full: the statsmodels
    #    results), the intercepts table and the bootstrap draws.
    models_path = os.path.join(output_dir, f"{dataset_name}_batch_effect_models.pkl")
    with open(models_path, 'wb') as f:
        pickle.dump(all_results, f, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"Saved models ({save_models}): {models_path}")

    # 4. Per-FOV quality-control signals, when configured: fitted after the
    #    layers, against the random intercepts of the raw-count layer.
    if fov_signals is not None:
        library_intercepts = None
        for table in all_random_intercepts:
            raw = table[table['layer'] == 'none']
            raw = raw[np.isfinite(raw['random_intercept'].to_numpy(dtype=float))]
            if len(raw):
                library_intercepts = pd.Series(
                    raw['random_intercept'].to_numpy(dtype=float),
                    index=raw['fov'].astype(int).to_numpy())
        evaluate_fov_signals(
            sd_obj.tables['filtered'].obs, dataset_name, technology, output_dir,
            library_intercepts=library_intercepts, tissue_column=tissue_column,
            vc_column=vc_column, fov_order=fov_order,
            code_version=code_version, **fov_signals)

    # 5. End-of-run table: every layer with its class and status
    print(f"\n{'='*60}")
    print("Layers, response class and fit status")
    print(f"{'='*60}")
    if len(summary_df):
        table = summary_df.reindex(
            columns=['layer', 'response_class', 'fit_status']).fillna('')
        print(table.to_string(index=False))
        n_failed = int(table['fit_status'].astype(str).str.startswith('failed').sum())
        if n_failed:
            print(f"WARNING: {n_failed} of {len(table)} layers failed; their "
                  f"rows carry the error in fit_status.")

    print(f"\nBatch effect evaluation complete for {dataset_name}.")


# ============================================================================
# CLI
# ============================================================================

def build_parser():
    """Build argument parser for the batch effect evaluation CLI."""
    p = argparse.ArgumentParser(
        description="BISTRO: FOV Batch Effect Evaluation. "
                    "Fits OLS and MELM models per normalization method to "
                    "quantify the FOV-based intra-slide batch effect.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--zarr", required=True,
                   help="Path to the QC'd .zarr file")
    p.add_argument("--nextflow_output", required=True,
                   help="Path to the Nextflow output directory "
                        "(must contain a norm/ subdirectory)")
    p.add_argument("--technology", required=True,
                   choices=["CosMx", "Xenium", "MERSCOPE"],
                   help="iST platform")
    p.add_argument("--tissue_annotation", required=True,
                   help="Path to tissue annotation file (.csv or .geojson)")
    p.add_argument("--output_dir", required=True,
                   help="Directory to write output files")
    p.add_argument("--dataset_name", default=None,
                   help="Dataset name (default: inferred from zarr path)")
    p.add_argument("--metadata", default=None,
                   help="Path to enriched metadata CSV from assign_fov.py "
                        "(if not provided, searches nextflow_output/norm/)")
    p.add_argument("--he_alignment", default=None,
                   help="Path to 3x3 H&E-to-Xenium alignment affine CSV "
                        "(no header). Only used for GeoJSON annotations.")
    p.add_argument("--pixel_size", type=float, default=0.2125,
                   help="Image pixel size in um (default 0.2125)")
    p.add_argument("--n_boot_ci", type=int, default=200,
                   help="Number of bootstrap iterations for the intervals of "
                        "tau-squared and of the FOV variance share (default "
                        "200). 0 is the preview mode: no bootstrap, intervals "
                        "NaN, ci_method 'none'")
    p.add_argument("--n_jobs", type=int, default=None,
                   help="Parallel workers for the bootstrap. Pass task.cpus; "
                        "the default oversubscribes under SLURM.")
    p.add_argument("--ci_scheme", choices=["cluster", "within"], default="cluster",
                   help="Bootstrap resampling unit for the tau^2 interval. "
                        "'cluster' resamples FOVs (variance-component interval, "
                        "the default); 'within' resamples cells inside a fixed "
                        "FOV set (conditional interval, much narrower).")
    p.add_argument("--use_log", action="store_true", default=True,
                   help="Accepted and ignored by the per-layer evaluation: "
                        "the class of a layer decides its transform")
    p.add_argument("--diagnostic_fov_ols", action="store_true", default=False,
                   help="Also fit the OLS with tissue plus FOV dummies "
                        "(diagnostic; aic_with_fov, bic_with_fov)")
    p.add_argument("--save_models", choices=["light", "full"], default="light",
                   help="What the per-layer checkpoint and the models file "
                        "hold: 'light' (default) the parameter tables, cov_re, "
                        "vcomp, scale, llf, converged, nobs, the intercepts "
                        "and the bootstrap draws; 'full' the statsmodels "
                        "results objects")
    p.add_argument("--vc_column", default=None,
                   help="Column in obs that FOVs are nested in (e.g. "
                        "'patient' for a TMA). It becomes the grouping factor "
                        "and FOV a variance component within it. If not "
                        "provided, FOV is the only random intercept.")
    p.add_argument("--fixed_effect_column", default=None,
                   help="obs column to use as the fixed effect instead of the "
                        "tissue annotation (e.g. 'location' for a TMA).")
    p.add_argument("--fov_order", default=None,
                   help="CSV with the columns fov and order: the FOV index is "
                        "the rank of the FOV in this order instead of the rank "
                        "of its identifier. Every FOV of the run must be listed.")
    p.add_argument("--fov_signals", action="store_true", default=False,
                   help="Also run the per-FOV quality-control signal "
                        "diagnostic: each configured signal is tested for a "
                        "FOV effect, a drift on the FOV index and a FOV "
                        "effect shared with library size")
    p.add_argument("--negative_column", default="total_counts_Negative",
                   help="obs column of the negative-probe count per cell "
                        "(--fov_signals); empty: the signal is skipped")
    p.add_argument("--system_column", default="total_counts_System",
                   help="obs column of the system-probe count per cell "
                        "(--fov_signals); empty: the signal is skipped")
    p.add_argument("--area_column", default="area_um2",
                   help="obs column of the cell area (--fov_signals); empty: "
                        "the signal is skipped")
    p.add_argument("--intensity_columns", default="",
                   help="Comma-separated obs columns of per-cell intensities "
                        "(--fov_signals); no default")
    p.add_argument("--transcript_file", default="",
                   help="Transcript table (CSV or Parquet, one row per "
                        "transcript) for the assignment fraction "
                        "(--fov_signals); no default")
    p.add_argument("--transcript_fov_column", default="",
                   help="FOV column of the transcript table")
    p.add_argument("--transcript_cell_column", default="",
                   help="Cell column of the transcript table; an empty value, "
                        "0, -1 or UNASSIGNED marks an unassigned transcript")
    p.add_argument("--unassigned_fraction_column", default="",
                   help="obs column with the unassigned-transcript fraction "
                        "of the FOV, used when no transcript table is given")
    p.add_argument("--checkpoint_dir", default=None,
                   help="Directory for per-layer checkpoints, persistent "
                        "across job restarts. Layers with a complete "
                        "checkpoint are skipped on resume. Defaults to "
                        "<output_dir>/checkpoints.")
    return p


def main():
    """CLI entry point."""
    args = build_parser().parse_args()
    fov_signals = None
    if args.fov_signals:
        fov_signals = {
            'negative_column': args.negative_column,
            'system_column': args.system_column,
            'area_column': args.area_column,
            'intensity_columns': [c.strip() for c in args.intensity_columns.split(',')
                                  if c.strip()],
            'transcript_file': args.transcript_file,
            'transcript_fov_column': args.transcript_fov_column,
            'transcript_cell_column': args.transcript_cell_column,
            'unassigned_fraction_column': args.unassigned_fraction_column,
        }
    run_batch_effect_pipeline(
        zarr_path=args.zarr,
        nextflow_output=args.nextflow_output,
        technology=args.technology,
        tissue_annotation_path=args.tissue_annotation,
        output_dir=args.output_dir,
        dataset_name=args.dataset_name,
        use_log=args.use_log,
        metadata_csv=args.metadata,
        he_alignment_path=args.he_alignment,
        pixel_size=args.pixel_size,
        n_boot_ci=args.n_boot_ci,
        vc_column=args.vc_column,
        checkpoint_dir=args.checkpoint_dir,
        fixed_effect_column=args.fixed_effect_column,
        n_jobs=args.n_jobs,
        ci_scheme=args.ci_scheme,
        diagnostic_fov_ols=args.diagnostic_fov_ols,
        save_models=args.save_models,
        fov_order_path=args.fov_order,
        fov_signals=fov_signals,
    )


if __name__ == "__main__":
    main()