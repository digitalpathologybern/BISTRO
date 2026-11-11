"""
BISTRO utilities: shared helper functions and constants.

All functions in this module are pure (stateless) and shared across
the evaluation scripts. Sources are noted per function.

Coordinate convention
---------------------
All spatial coordinates are in **micrometers (um)**. Column names:
  - x_local_um, y_local_um   : cell centroid within its FOV
  - x_global_um, y_global_um : cell centroid in slide coordinates
  - fov_center_x_um, fov_center_y_um : FOV center in slide coordinates
  - area_um2                  : cell area in square micrometers
"""

import warnings

import numpy as np
import pandas as pd
from scipy.stats import chi2


# ============================================================================
# Constants
# Source: 02_transformation.ipynb, cell 48
# ============================================================================

TRANSFORM_ORDER = [
    "raw", "log(x+1)", "log(x+0.01)", "log(x+0.1)",
    "log(x+0.5)", "log(x+10)", "sqrt",
    "acosh", "pearson_residuals",
]

NORM_ORDER = [
    "none", "cpm", "cp100", "cp10k", "scran",
    "deseq2", "tmm", "areaNorm",
    "spanorm.logpac", "spanorm.pearson", "scTransform",
]

RAW_ONLY_NORMS = {"scTransform", "spanorm.logpac", "spanorm.pearson"}
COMPOUND_NORMS = {"spanorm-logpac", "spanorm-pearson"}


# ============================================================================
# Library size computation
# Source: NormAnalyzerPipeline._calculate_ls (norm_analyzer.py, line 244)
# ============================================================================

def calculate_library_size(matrix):
    """
    Compute per-cell library size (sum of counts across genes).

    Handles both dense numpy arrays and scipy sparse matrices.

    Parameters
    ----------
    matrix : np.ndarray or scipy.sparse matrix
        Cell-by-gene expression matrix.

    Returns
    -------
    np.ndarray
        1-D array of library sizes, one per cell.
    """
    if hasattr(matrix, 'A1') or 'scipy' in str(type(matrix)):
        library_sizes = matrix.sum(axis=1).A1
    else:
        library_sizes = matrix.sum(axis=1)

    return library_sizes


# ============================================================================
# Response class of a normalization layer (batch-effect evaluation)
# ============================================================================

# Thresholds of the class gate. Module constants, not command-line flags.
ROWSUM_REL_TOL = 1e-6        # a cell is within tolerance when |L_i / median(L) - 1| is below it
CONSTANT_MIN_SHARE = 0.999   # share of cells within tolerance above which a layer is constant-sum
# Method list of the cross-check: the layers that fix every cell's total by
# construction. scran joins it above SCRAN_CONSTANT_ABOVE cells, where
# bin/normalization/scran_norm.R estimates its size factors on a subsample of
# N_SUB = min(50000, n_cells) cells and extrapolates the rest in proportion to
# library size.
CONSTANT_SUM_METHODS = ('cp100', 'cp10k', 'cpm')
SCRAN_CONSTANT_ABOVE = 50000


def classify_layer_response(rowsum64, layer_name, n_cells,
                            rel_tol=ROWSUM_REL_TOL,
                            min_share=CONSTANT_MIN_SHARE):
    """
    Class of a normalization layer on one dataset, decided from its float64
    row sums before any model is fitted.

    The row sums are those of the CSV values, computed in float64 at load time
    (obs['rowsum64__<layer>'], data_loader.load_layer_into_spatialdata). The
    rules are applied in this order:

    1. ``constant_sum``: at least ``min_share`` of the cells have
       |L_i / median(L) - 1| < ``rel_tol``, or every cell outside that
       tolerance has a row sum of exactly 0. Every cell has the same total by
       construction, the library size has no variance and the FOV models are
       not defined.
    2. ``pearson_residual``: not constant, and at least one row sum is negative
       or non-finite. The row sum is a signed total of residuals, not a
       library size.
    3. ``library_size``: everything else.

    The method list (CONSTANT_SUM_METHODS; scran when ``n_cells`` exceeds
    SCRAN_CONSTANT_ABOVE) is evaluated beside the data rule. A disagreement is
    printed as a WARNING and returned in ``class_name_check``; the data rule
    decides.

    Parameters
    ----------
    rowsum64 : array-like of float
        Per-cell row sums of the layer, float64, all cells of the layer.
    layer_name : str
        Name of the normalization layer (only used by the cross-check).
    n_cells : int
        Number of cells of the dataset (only used by the cross-check).
    rel_tol, min_share : float
        Thresholds of rule 1.

    Returns
    -------
    dict
        response_class : 'library_size' | 'constant_sum' | 'pearson_residual'
        response : 'log1p_rowsum' | 'mean_residual_clipped' | None
        rowsum_median : median row sum over the finite row sums
        rowsum_rel_spread : sd of the finite row sums over |median|
        share_within_tol : share of cells with |L_i / median - 1| < rel_tol
        n_zero_rowsum, n_neg_rowsum, n_nonfinite_rowsum : cell counts
        class_name_check : 'agree', or the text of the disagreement
    """
    L = np.asarray(rowsum64, dtype=np.float64).ravel()
    finite = np.isfinite(L)
    n_nonfinite = int((~finite).sum())
    n_zero = int((L == 0).sum())
    n_neg = int((L[finite] < 0).sum())

    if finite.any():
        median = float(np.median(L[finite]))
        spread = (float(np.std(L[finite]) / abs(median)) if median != 0
                  else np.nan)
    else:
        median, spread = np.nan, np.nan

    if not np.isfinite(median):
        within = np.zeros(L.shape, dtype=bool)
    elif median == 0:
        within = finite & (L == 0)
    else:
        with np.errstate(invalid='ignore', over='ignore'):
            within = finite & (np.abs(L / median - 1.0) < rel_tol)
    share = float(within.mean()) if L.size else np.nan

    outside = ~within
    only_zero_outside = bool(outside.any() and within.any()
                             and np.all(L[outside] == 0))
    if L.size and (share >= min_share or only_zero_outside):
        response_class, response = 'constant_sum', None
    elif n_neg > 0 or n_nonfinite > 0:
        response_class, response = 'pearson_residual', 'mean_residual_clipped'
    else:
        response_class, response = 'library_size', 'log1p_rowsum'

    name = str(layer_name).lower()
    name_constant = (name in CONSTANT_SUM_METHODS
                     or (name == 'scran' and n_cells > SCRAN_CONSTANT_ABOVE))
    if name_constant == (response_class == 'constant_sum'):
        name_check = 'agree'
    else:
        expected = 'constant_sum' if name_constant else 'not constant_sum'
        name_check = (f"disagree: the method list expects {expected}, "
                      f"the data rule gives {response_class}")
        print(f"  WARNING: layer '{layer_name}': {name_check} "
              f"(share within tolerance {share:.6f}, {n_zero} zero row sums); "
              f"the data rule decides.")

    return {
        'response_class': response_class,
        'response': response,
        'rowsum_median': median,
        'rowsum_rel_spread': spread,
        'share_within_tol': share,
        'n_zero_rowsum': n_zero,
        'n_neg_rowsum': n_neg,
        'n_nonfinite_rowsum': n_nonfinite,
        'class_name_check': name_check,
    }


# ============================================================================
# Statistical helpers for batch effect evaluation
# Source: nested functions inside NormAnalyzerPipeline._process_layer_fast
#         (norm_analyzer.py, lines 1694-1705)
# ============================================================================

def var_ci_chisq(var_hat, n_groups, alpha=0.05):
    """
    Chi-squared approximation for confidence interval of random intercept
    variance (tau-squared).

    Implements Equation 5 from the BISTRO manuscript.

    Parameters
    ----------
    var_hat : float
        Estimated variance of the random intercept.
    n_groups : int
        Number of FOV groups.
    alpha : float
        Significance level (default 0.05 for 95% CI).

    Returns
    -------
    np.ndarray
        Array [lower_bound, upper_bound] of the confidence interval.
    """
    df = max(n_groups - 1, 1)
    lower = (df * var_hat) / chi2.ppf(1 - alpha / 2, df)
    upper = (df * var_hat) / chi2.ppf(alpha / 2, df)
    return np.array([lower, upper])


# Optimizer of every mixed-model fit of the batch-effect stage (the ML and the
# REML fit of a layer, the bootstrap refits and the fits of the drift
# comparison): Powell, at most 200 iterations, stopped at a relative tolerance
# of 1e-10 on the parameters (xtol) and of 1e-14 on the log-likelihood (ftol).
MELM_FIT_KWARGS = dict(method=["powell"], maxiter=200, xtol=1e-10, ftol=1e-14)
# MixedLM.fit hands xtol to the Powell optimizer and warns that it does not
# read the argument itself.
warnings.filterwarnings("ignore", message="Argument xtol not used by MixedLM.fit")


def _pin_blas_threads():
    """
    Pool initializer: one BLAS/OpenMP thread per bootstrap worker.

    Sets OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS to '1' in the
    worker. A worker forked from a process whose BLAS is already initialised
    keeps that library's thread count whatever the environment says, so the
    running thread pools are limited too when threadpoolctl is available.
    Without pinning every worker opens a full thread pool and the refits
    oversubscribe the allocation.
    """
    import os
    for var in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[var] = '1'
    try:
        from threadpoolctl import threadpool_limits
        threadpool_limits(limits=1)
    except Exception:
        pass


def _bootstrap_refit_worker(args):
    """
    One bootstrap iteration for the random-intercept variance.

    scheme='cluster' resamples the groups with replacement, relabelling each draw
    with a fresh synthetic group id. scheme='within' resamples cells inside each
    FOV. With nested_col the groups are patients and the FOVs in nested_col are
    relabelled per draw too, so a patient drawn twice contributes two sets of
    FOVs; tau-squared is then the FOV variance component, not the group variance.

    Parameters
    ----------
    args : tuple
        (boot_idx, df, formula, group_col, seed, scheme, vc_formula, nested_col)

    Returns
    -------
    tuple of float
        (tau2, sigma2, group_var) from the refitted model: the FOV variance,
        the residual variance and, with nested_col, the variance of the group
        (patient) intercept (np.nan otherwise). (np.nan, np.nan, np.nan) when
        the refit fails.
    """
    import statsmodels.formula.api as smf

    boot_idx, df, formula, group_col, seed, scheme, vc_formula, nested_col = args
    rng = np.random.default_rng(seed + boot_idx)

    if scheme == "cluster":
        groups = list(df.groupby(group_col, observed=True).indices.items())
        picks = rng.choice(len(groups), size=len(groups), replace=True)
        parts = []
        for new_id, gi in enumerate(picks):
            part = df.iloc[groups[gi][1]].copy()
            part["_boot_group"] = new_id
            if nested_col:
                part[nested_col] = f"B{new_id}_" + part[nested_col].astype(str)
            parts.append(part)
        df_boot = pd.concat(parts, ignore_index=True)
        fit_groups = df_boot["_boot_group"]
    else:
        parts = []
        for _, group_df in df.groupby(nested_col or group_col, observed=True):
            n = len(group_df)
            parts.append(group_df.iloc[rng.choice(n, size=n, replace=True)])
        df_boot = pd.concat(parts, ignore_index=True)
        fit_groups = df_boot[group_col]

    # A fixed-effect level that no drawn group carries would be an all-zero
    # column and a singular fit.
    for col in df_boot.select_dtypes("category").columns:
        df_boot[col] = df_boot[col].cat.remove_unused_categories()

    try:
        kwargs = dict(formula=formula, groups=fit_groups, data=df_boot,
                      re_formula="~1")
        if vc_formula:
            kwargs["vc_formula"] = vc_formula
        model = smf.mixedlm(**kwargs).fit(reml=True, **MELM_FIT_KWARGS)
        if nested_col:
            return (float(model.vcomp[0]), float(model.scale),
                    float(model.cov_re.iloc[0, 0]))
        return (float(model.cov_re.iloc[0, 0]), float(model.scale), np.nan)
    except Exception:
        return (np.nan, np.nan, np.nan)


def bootstrap_var_ci(df, formula, group_col, n_boot=200, alpha=0.05,
                     seed=42, n_jobs=None, scheme="cluster", vc_formula=None,
                     nested_col=None):
    """
    Nonparametric cluster bootstrap interval for the random-intercept variance
    (tau-squared) of a mixed-effects linear model, and for the FOV variance
    share tau2 / (tau2 + sigma2).

    scheme selects the resampling unit: 'cluster' (the default) resamples the
    groups with replacement and relabels them, 'within' resamples cells inside
    a fixed set of FOVs (a conditional interval, much narrower). vc_formula,
    when given, is carried into every refit. The interval is the percentile
    interval over the successful refits.

    Parameters
    ----------
    df : pd.DataFrame
        The modelling dataframe with dependent variable, fixed effects,
        and group column.
    formula : str
        The model formula (e.g. 'log_LS ~ C(tissue_annotations)').
    group_col : str
        Column name for the grouping variable (FOV, or the patient when
        nested_col is given).
    n_boot : int
        Number of bootstrap iterations (default 200). 0 skips the bootstrap:
        the intervals are NaN and n_boot_ok is 0 (preview mode).
    alpha : float
        Significance level (default 0.05 for 95% CI).
    seed : int
        Random seed; draw b uses seed + b.
    n_jobs : int or None
        Number of parallel workers. Pass task.cpus under SLURM.
    scheme : {'cluster', 'within'}
        Resampling unit. 'cluster' resamples FOVs, 'within' resamples cells.
    vc_formula : dict or None
        Extra variance components, passed through to every refit.
    nested_col : str or None
        FOV column nested in group_col. When given, the interval is for the
        FOV variance component and whole groups are resampled with their FOVs.

    Returns
    -------
    dict
        var_ci_lower, var_ci_upper : percentiles 100*alpha/2 and
            100*(1-alpha/2) of tau2 over the successful draws
        icc_ci_lower, icc_ci_upper : the same percentiles of the FOV variance
            share per draw, tau2 / (tau2 + sigma2); with nested_col the core
            share tau2 / (tau2 + group_var + sigma2)
        icc_patient_ci_lower, icc_patient_ci_upper : with nested_col, the same
            percentiles of the group share group_var / (tau2 + group_var +
            sigma2); NaN otherwise
        n_boot_ok, n_boot_failed : draws whose refit returned a value, and
            draws whose refit failed
        draws : pd.DataFrame with one row per draw (boot_idx, tau2, sigma2,
            group_var), failed draws as NaN
    """
    import os
    from concurrent.futures import ProcessPoolExecutor

    nan = np.nan
    out = {
        'var_ci_lower': nan, 'var_ci_upper': nan,
        'icc_ci_lower': nan, 'icc_ci_upper': nan,
        'icc_patient_ci_lower': nan, 'icc_patient_ci_upper': nan,
        'n_boot_ok': 0, 'n_boot_failed': 0,
        'draws': pd.DataFrame(columns=['boot_idx', 'tau2', 'sigma2',
                                       'group_var']),
    }
    if n_boot is None or n_boot <= 0:
        return out

    if n_jobs is None:
        n_jobs = min(n_boot, os.cpu_count() or 4)
    n_jobs = max(1, int(n_jobs))

    # Prepare worker arguments
    worker_args = [
        (b, df, formula, group_col, seed, scheme, vc_formula, nested_col)
        for b in range(n_boot)
    ]

    # Run bootstrap in parallel, one BLAS thread per worker
    with ProcessPoolExecutor(max_workers=n_jobs,
                             initializer=_pin_blas_threads) as executor:
        results = list(executor.map(_bootstrap_refit_worker, worker_args))

    draws = pd.DataFrame(results, columns=['tau2', 'sigma2', 'group_var'])
    draws.insert(0, 'boot_idx', np.arange(n_boot))
    ok = draws['tau2'].notna() & draws['sigma2'].notna()
    out['draws'] = draws
    out['n_boot_ok'] = int(ok.sum())
    out['n_boot_failed'] = int((~ok).sum())

    if out['n_boot_ok'] < 10:
        print(f"  WARNING: only {out['n_boot_ok']} successful bootstrap "
              f"iterations (out of {n_boot}), CI may be unreliable")
        if out['n_boot_ok'] == 0:
            return out

    tau2 = draws.loc[ok, 'tau2'].to_numpy(dtype=float)
    sigma2 = draws.loc[ok, 'sigma2'].to_numpy(dtype=float)
    lo, hi = 100 * alpha / 2, 100 * (1 - alpha / 2)
    out['var_ci_lower'] = float(np.percentile(tau2, lo))
    out['var_ci_upper'] = float(np.percentile(tau2, hi))

    if nested_col:
        group_var = draws.loc[ok, 'group_var'].to_numpy(dtype=float)
        total = tau2 + group_var + sigma2
        share_group = group_var / total
        out['icc_patient_ci_lower'] = float(np.percentile(share_group, lo))
        out['icc_patient_ci_upper'] = float(np.percentile(share_group, hi))
    else:
        total = tau2 + sigma2
    share = tau2 / total
    out['icc_ci_lower'] = float(np.percentile(share, lo))
    out['icc_ci_upper'] = float(np.percentile(share, hi))

    return out


# Absolute tolerance on the likelihood-ratio statistic. At a boundary fit the
# two maximized log-likelihoods agree only to rounding, so the statistic is a
# numerical zero of either sign: below the tolerance it is zero and p = 1.
LRT_ZERO_TOL = 1e-3


def lrt_pvalue(model_restricted, model_full, n_vc=1, boundary=True,
               tol=LRT_ZERO_TOL):
    """
    Likelihood ratio test p-value comparing a restricted model to a full model.

    Implements Equation 3 from the BISTRO manuscript:
        Lambda = 2 * (loglik_full - loglik_restricted)

    Referenced to the boundary-corrected mixture
        0.5 * chi2_{n_vc} + 0.5 * chi2_{n_vc - 1}
    (Self and Liang 1987; Stram and Lee 1994). With one variance component
    tested (n_vc = 1) chi2_0 is a point mass at zero, so
        p = 0.5 * P(chi2_1 >= Lambda)   for Lambda > 0
        p = 1                           for Lambda = 0,
    a statistic below ``tol`` counting as zero.

    Parameters
    ----------
    model_restricted : statsmodels results object
        The restricted (null) model (e.g., OLS without FOV).
    model_full : statsmodels results object
        The full model (e.g., MELM with FOV random intercept).
    n_vc : int
        Number of variance components the full model adds over the restricted one.
    boundary : bool
        Use the boundary-corrected mixture reference. Set False to reproduce
        the naive chi2_{n_vc} test.
    tol : float
        Absolute zero tolerance on the statistic (default LRT_ZERO_TOL).

    Returns
    -------
    float
        p-value from the likelihood ratio test.
    """
    lr_stat = 2 * (model_full.llf - model_restricted.llf)
    if lr_stat < tol:
        return 1.0
    if not boundary:
        return float(chi2.sf(lr_stat, n_vc))
    if n_vc > 1:
        return float(0.5 * (chi2.sf(lr_stat, n_vc) + chi2.sf(lr_stat, n_vc - 1)))
    return float(0.5 * chi2.sf(lr_stat, 1))


# ============================================================================
# FOV size definitions (in micrometers)
# Source: NormAnalyzerPipeline._get_fov_size (norm_analyzer.py, line 211)
#
# Updated: values are now in micrometers (um), matching the standardized
# coordinate schema where all spatial columns are in um.
# ============================================================================

# Xenium rasterisation pitch in um. Override per dataset with params.fovTileUm.
XENIUM_TILE_UM = [600.0, 720.0]
XENIUM_TILE_UM_PROTOTYPE = [600.0, 875.0]


def get_fov_size(technology, scale=1, tile_um=None):
    """
    Return the FOV tile dimensions [width_um, height_um] for a given
    iST technology, used for pseudo-FOV rasterization.

    All values are in **micrometers**.


    Parameters
    ----------
    technology : str
        One of 'CosMx', 'Xenium', 'MERSCOPE'.
    scale : float
        Scaling factor applied to the FOV dimensions (default 1).
    tile_um : sequence of two floats, optional
        Explicit [width_um, height_um] pitch, overriding the default.

    Returns
    -------
    list
        [width_um, height_um].
    """
    if tile_um is not None:
        w, h = float(tile_um[0]), float(tile_um[1])
        return [w / scale, h / scale]
    if technology == 'Xenium':
        return [XENIUM_TILE_UM[0] / scale, XENIUM_TILE_UM[1] / scale]
    elif technology == 'CosMx':
        return [510.72, 510.72]
    elif technology == 'MERSCOPE':
        # TODO: verify MERSCOPE pixel size and derive FOV dimensions in um
        return [223 / scale, 223 / scale]
    else:
        raise ValueError(f"Unknown technology: {technology}")


# ============================================================================
# FOV rasterization for Xenium / MERSCOPE
# Source: rasterize_gene_expression standalone function (norm_analyzer.py, line 16)
#
# Updated: coordinates are now in um (no /1000 conversion), tile sizes in um,
# output center columns use new naming convention.
# ============================================================================

COORD_NN_MIN_UM = 2.0
COORD_NN_MAX_UM = 200.0
COORD_NN_AREA_RATIO_MIN = 0.25


def validate_coordinate_scale(meta, technology, raise_on_fail=True,
                              sample_n=20000, seed=0):
    """
    Check that cell centroid coordinates are plausibly in micrometers.

    The primary test compares the median nearest-neighbour distance between
    centroids against the square root of the median cell area from the same
    table. Both are lengths in micrometers, so their ratio is dimensionless
    and independent of tissue density and platform, while a coordinate array
    scaled by a wrong unit factor moves the numerator only.

    When no area column is present the test falls back to an absolute range
    on the nearest-neighbour distance.

    Parameters
    ----------
    meta : pd.DataFrame
        Cell metadata carrying a coordinate pair and, ideally, 'area_um2'.
    technology : str
        Platform name, used only in the message.
    raise_on_fail : bool
        Raise ValueError instead of warning.
    sample_n : int
        Number of cells sampled for the neighbour search.
    seed : int
        Seed for the subsample.

    Returns
    -------
    dict
        median_nn_um, median_area_um2, nn_area_ratio, n_sampled,
        coord_columns, test, ok.
    """
    import numpy as np

    blank = {'median_nn_um': None, 'median_area_um2': None,
             'nn_area_ratio': None, 'n_sampled': 0,
             'coord_columns': None, 'test': None, 'ok': None}

    for xc, yc in (('x_global_um', 'y_global_um'),
                   ('x_local_um', 'y_local_um'),
                   ('x_centroid', 'y_centroid')):
        if xc in meta.columns and yc in meta.columns:
            break
    else:
        return blank

    xy = meta[[xc, yc]].to_numpy(dtype=float)
    keep = np.isfinite(xy).all(axis=1)
    xy = xy[keep]
    if len(xy) < 10:
        return dict(blank, n_sampled=int(len(xy)), coord_columns=(xc, yc))

    area = None
    if 'area_um2' in meta.columns:
        a = meta.loc[keep, 'area_um2'].to_numpy(dtype=float)
    else:
        a = None

    if len(xy) > sample_n:
        idx = np.random.default_rng(seed).choice(len(xy), sample_n,
                                                 replace=False)
        xy = xy[idx]
        if a is not None:
            a = a[idx]

    if a is not None:
        a = a[np.isfinite(a) & (a > 0)]
        if len(a) >= 10:
            area = float(np.median(a))

    from scipy.spatial import cKDTree
    d, _ = cKDTree(xy).query(xy, k=2)
    median_nn = float(np.median(d[:, 1]))

    if area:
        ratio = median_nn / np.sqrt(area)
        ok = ratio >= COORD_NN_AREA_RATIO_MIN
        test = 'nn_over_sqrt_area'
        detail = (f"median nearest-neighbour distance {median_nn:.2f} um "
                  f"against sqrt(median cell area) {np.sqrt(area):.2f} um "
                  f"gives a ratio of {ratio:.3f}, below the minimum "
                  f"{COORD_NN_AREA_RATIO_MIN}")
    else:
        ratio = None
        ok = COORD_NN_MIN_UM <= median_nn <= COORD_NN_MAX_UM
        test = 'nn_absolute_range'
        detail = (f"median nearest-neighbour distance {median_nn:.2f} um is "
                  f"outside [{COORD_NN_MIN_UM}, {COORD_NN_MAX_UM}] um")

    result = {'median_nn_um': median_nn, 'median_area_um2': area,
              'nn_area_ratio': (float(ratio) if ratio is not None else None),
              'n_sampled': int(len(xy)), 'coord_columns': (xc, yc),
              'test': test, 'ok': bool(ok)}

    if not ok:
        msg = (f"Coordinate scale check failed for {technology} on "
               f"{xc}/{yc}: {detail}. Coordinates are probably not in "
               f"micrometers.")
        if raise_on_fail:
            raise ValueError(msg)
        print(f"  WARNING: {msg}")

    return result


def rasterize_fov_grid(meta, tile_size_um, min_cells_per_fov=0,
                       scan_axis='row', fov_col='fov'):
    """
    Assign pseudo-FOV identifiers to cells by binning spatial coordinates
    into a regular grid. Used for platforms that do not natively report
    FOV indices (Xenium, MERSCOPE).

    The scan_axis parameter controls the direction of FOV numbering:
      - 'row' (default): iterate y-bins top-to-bottom, within each row
        iterate x-bins left-to-right. Horizontal raster scan.
      - 'col' (perpendicular): iterate x-bins left-to-right, within each
        column iterate y-bins top-to-bottom. Vertical raster scan.

    If min_cells_per_fov > 0, small FOVs are merged with the preceding
    FOV (used only for SpaNorm compatibility). Default (0): every tile
    gets its own FOV.

    Parameters
    ----------
    meta : pd.DataFrame
        Cell metadata with columns 'x_local_um' and 'y_local_um'
        (coordinates in micrometers).
    tile_size_um : list
        [width_um, height_um] of each pseudo-FOV tile, in micrometers.
    min_cells_per_fov : int
        Minimum cells per FOV; smaller FOVs are merged (default 0 = no merging).
    scan_axis : str
        Rasterization direction: 'row' (y-primary, default) or 'col'
        (x-primary, perpendicular).
    fov_col : str
        Name of the output FOV column (default 'fov'). Use e.g. 'fov_perp'
        to store a perpendicular assignment alongside the default.

    Returns
    -------
    pd.DataFrame
        Input DataFrame with added columns:
          '{fov_col}', 'fov_center_x_um', 'fov_center_y_um'
        (or '{fov_col}_center_x_um', '{fov_col}_center_y_um' if fov_col != 'fov').
    """
    meta = meta.copy()

    # Bin coordinates directly in um (no unit conversion needed)
    meta['_x_bin'] = np.floor(meta['x_local_um'] / tile_size_um[0]).astype(int)
    meta['_y_bin'] = np.floor(meta['y_local_um'] / tile_size_um[1]).astype(int)

    # Build list of FOV keys in raster order.
    fov_keys_ordered = []

    if scan_axis == 'row':
        # Row-primary: iterate y (top-to-bottom), then x (left-to-right)
        unique_y_bins = sorted(meta['_y_bin'].unique())
        for y in unique_y_bins:
            x_bins = sorted(meta.loc[meta['_y_bin'] == y, '_x_bin'].unique())
            for x in x_bins:
                fov_keys_ordered.append(f"{x}_{y}")
    elif scan_axis == 'col':
        # Column-primary (perpendicular): iterate x (left-to-right), then y (top-to-bottom)
        unique_x_bins = sorted(meta['_x_bin'].unique())
        for x in unique_x_bins:
            y_bins = sorted(meta.loc[meta['_x_bin'] == x, '_y_bin'].unique())
            for y in y_bins:
                fov_keys_ordered.append(f"{x}_{y}")
    else:
        raise ValueError(f"scan_axis must be 'row' or 'col', got '{scan_axis}'")

    # Assign temporary fov ids
    temp_fov_ids = {key: idx for idx, key in enumerate(fov_keys_ordered)}
    meta['_key'] = meta['_x_bin'].astype(str) + '_' + meta['_y_bin'].astype(str)
    meta['_temp_fov'] = meta['_key'].map(temp_fov_ids)

    # Count number of cells per temporary FOV
    fov_counts = (
        meta.groupby('_temp_fov')
        .size()
        .reset_index(name='cell_count')
        .sort_values('_temp_fov')
    )

    # Assign FOV labels. If min_cells_per_fov > 0, small FOVs are merged
    # into the preceding FOV (used only for SpaNorm compatibility).
    # Default (min_cells_per_fov=0): every tile gets its own FOV.
    fov_label_map = {}
    fov_counter = 0
    prev_valid_fov = 0

    for i, row in fov_counts.iterrows():
        this_fov = row['_temp_fov']
        count = row['cell_count']
        if min_cells_per_fov == 0 or fov_counter == 0 or count >= min_cells_per_fov:
            fov_label_map[this_fov] = fov_counter
            prev_valid_fov = fov_counter
            fov_counter += 1
        else:
            fov_label_map[this_fov] = prev_valid_fov

    # Assign final FOV labels and centers using the caller-specified column names
    center_x_col = 'fov_center_x_um' if fov_col == 'fov' else f'{fov_col}_center_x_um'
    center_y_col = 'fov_center_y_um' if fov_col == 'fov' else f'{fov_col}_center_y_um'

    meta[fov_col] = meta['_temp_fov'].map(fov_label_map)
    meta[center_x_col] = (meta['_x_bin'] + 0.5) * tile_size_um[0]
    meta[center_y_col] = (meta['_y_bin'] + 0.5) * tile_size_um[1]

    # Cleanup temporary columns
    meta.drop(columns=['_x_bin', '_y_bin', '_key', '_temp_fov'], inplace=True)

    return meta


# ============================================================================
# Layer name parsing
# Source: 02_transformation.ipynb, cell 48 (line 171)
# ============================================================================

def parse_layer(layer):
    """
    Split a compound layer name into (normalization, transformation).

    Handles special compound normalization names like 'spanorm-logpac'
    which should be parsed as normalization='spanorm.logpac', transformation='raw',
    rather than splitting at the first hyphen.

    Parameters
    ----------
    layer : str
        Layer name, e.g. 'cpm-log(x+1)', 'spanorm-logpac', 'scTransform'.

    Returns
    -------
    tuple
        (normalization, transformation) strings.
    """
    layer = str(layer)
    for cn in sorted(COMPOUND_NORMS, key=len, reverse=True):
        if layer == cn:
            return cn.replace("-", "."), "raw"
        if layer.startswith(cn + "-"):
            return cn.replace("-", "."), layer[len(cn) + 1:]
    if "-" not in layer:
        return layer, "raw"
    norm, trans = layer.split("-", 1)
    return norm, trans