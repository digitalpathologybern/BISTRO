#!/usr/bin/env python
"""
BISTRO Spatial Niche Identification
===================================

Identifies cellular niches with BANKSY (pybanksy) on one normalized layer and
evaluates them. The areas delineated by a pathologist are called tissue
regions; the clusters inferred by BANKSY are called cellular niches.

Model, per layer
----------------
  1. The layer is restricted to the genes flagged True for it in the HVG mask
     of the configured threshold (hvg/top_<fraction>_selected_hvg_per_method.csv).
  2. pybanksy builds the spatial neighbour graphs on the cell centroids in
     micrometres (initialize_banksy: k_geom neighbours, scaled Gaussian decay,
     azimuthal Gabor filter up to order max_m).
  3. The BANKSY matrix of each mixing parameter lambda is the concatenation of
     the z-scored own expression, the z-scored neighbour mean and the z-scored
     azimuthal Gabor filter term, the blocks weighted as pybanksy weights them
     (banksy.main.concatenate_all). Lambda 0 (--nonspatial_baseline) is the
     z-scored own expression alone.
  4. PCA to n_pcs components, then the pipeline's own clustering (k nearest
     neighbours on the embedding with cKDTree, igraph, Leiden with a fixed
     seed; the code of hvg_benchmark.leiden_from_pca) at each resolution.

Two engines compute steps 3 and 4 up to the embedding:
  --engine lean      (default) the blocks are kept in single precision and the
                     PCA is computed exactly from the covariance matrix of the
                     BANKSY matrix, accumulated in row chunks, so the matrix of
                     each lambda is never held in memory (the eigenvectors of
                     the covariance, as scikit-learn's covariance_eigh solver).
  --engine pybanksy  banksy.embed_banksy.generate_banksy_matrix followed by
                     sklearn.decomposition.PCA, in double precision. Needs
                     about ten times the memory; kept as the reference the
                     lean engine is tested against.

Diagnostics, per partition
--------------------------
  (i)   Enrichment of niche k within region r on the labelled cells,
        E_kr = n_kr N / (n_k n_r), written as log2; summarized per layer by
        the NMI between niche and region labels and by the mean over regions
        of the largest log2 enrichment of any niche in that region.
  (ii)  CHAOS: on coordinates standardized per axis within the slide, the mean
        over all cells of the distance to the nearest cell of the same niche.
  (iii) Pairwise ARI between the layers at the same setting (--pairwise, run
        once all layers are done).
  (iv)  For each region spanning at least two FOVs, the NMI between niche and
        FOV on its cells; summarized across regions weighted by cell number.
  The number of niches and the ARI between adjacent settings of the same layer
  (the parameter-stability profile) are written beside them. With
  --seed_replicates N, every setting is also clustered with N further Leiden
  seeds on the same graph, and the ARI between each replicate and the main
  partition is written: the reproducibility of the clustering step itself,
  against which the ARI between layers is read.

Diagnostics (i) and (iv) need region annotations that are not themselves
computational (--regions_are_computational false and a --tissue_annotation).
The enrichment is agreement with a reference supplied by the user; the other
diagnostics describe internal consistency and agreement between layers.

Outputs (in --output_dir)
-------------------------
  {dataset}_cell_regions.csv                               cell_ID, region
  {dataset}_niche_labels_{layer}_lambda{l}_res{r}.csv      cell_ID, niche
  {dataset}_niche_enrichment_{layer}_lambda{l}_res{r}.csv  log2 E_kr (niches x regions)
  {dataset}_niche_counts_{layer}_lambda{l}_res{r}.csv      n_kr (niches x regions)
  {dataset}_niche_fov_nmi_{layer}.csv                      NMI(niche, FOV) per region and setting
  {dataset}_niche_stability_{layer}.csv                    ARI between settings of the layer
  {dataset}_niche_seed_replicates_{layer}.csv              ARI between Leiden seeds per setting
  {dataset}_niche_summary_{layer}.csv                      one row per setting
  {dataset}_niche_timing_{layer}.csv                       wall time and peak memory per step
  checkpoints/{layer}/                                     embeddings and per-setting records

A rerun resumes: a setting whose labels and record exist is not recomputed,
and the embedding of a lambda is read from its checkpoint.

Usage
-----
    python niche_identification.py \\
        --norm_csv <run>/norm/<prefix>_counts_<layer>.csv --layer <layer> \\
        --hvg_mask <run>/hvg/top_0.75_selected_hvg_per_method.csv \\
        --metadata_csv <run>/norm/<prefix>_metadata.csv \\
        --tissue_annotation <geojson|csv|''> --he_alignment <csv|''> \\
        --pixel_size 0.2125 --lambdas 0.2,0.8 --resolutions 0.5,0.8,1.0 \\
        --k_geom 15 --n_pcs 20 --max_m 1 --nonspatial_baseline false \\
        --seed 1234 --output_dir <run>/evaluation/niche --dataset_name <dataset>

    python niche_identification.py --pairwise \\
        --labels_dir <run>/evaluation/niche --dataset_name <dataset> \\
        [--lambda 0.8 --resolution 0.8]
"""

import argparse
import csv
import json
import os
import re
import resource
import sys
import time
from glob import glob
from itertools import combinations

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'utils'))

UNLABELLED = 'None'
DECAY = 'scaled_gaussian'


def log(msg):
    """Print a timestamped log line (immediately flushed)."""
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def peak_rss_gb():
    """Peak resident memory of this process so far, in GB (ru_maxrss is in kB on Linux)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0 ** 2


def fmt(value):
    """A float as it appears in file names: 0.2 -> '0.2', 1 -> '1.0'."""
    return str(float(value))


def setting_tag(lam, res):
    return f"lambda{fmt(lam)}_res{fmt(res)}"


def atomic_write_csv(df, path, **kwargs):
    """Write a CSV through a temporary file, so that an interrupted job leaves no partial file."""
    tmp = f"{path}.tmp{os.getpid()}"
    df.to_csv(tmp, **kwargs)
    os.replace(tmp, path)


def str2bool(value):
    if isinstance(value, bool):
        return value
    if str(value).lower() in ('true', '1', 'yes'):
        return True
    if str(value).lower() in ('false', '0', 'no', ''):
        return False
    raise argparse.ArgumentTypeError(f"expected true or false, got {value!r}")


# ============================================================================
# INPUTS
# ============================================================================

def normalize_gene_name(name):
    """Gene names as bin/plotters/hvg_upset_plot.py writes them in the HVG mask."""
    for char in '-/ :_':
        name = name.replace(char, '.')
    return name


def read_hvg_genes(mask_csv, layer):
    """The genes flagged True for this layer in the HVG mask (normalized names)."""
    mask = pd.read_csv(mask_csv, index_col=0)
    if layer not in mask.columns:
        raise ValueError(f"layer {layer!r} is not a column of {mask_csv} "
                         f"(columns: {list(mask.columns)})")
    return set(mask.index[mask[layer] == True].astype(str))  # noqa: E712


def read_layer(norm_csv, hvg_genes, chunksize=20000):
    """
    Read the HVG columns of a normalized layer (cells x genes CSV, cell IDs in
    the first column) in row chunks, as single precision.

    Returns (cell_ids, gene_names, X, n_nan). NaN values are replaced by 0, as
    hvg_benchmark.compute_pca does; an infinite value is an error.
    """
    # The layers come in two layouts: a header with a label for the cell-ID
    # column (possibly empty), or, as R writes row names, a header one field
    # shorter than the rows (the scTransform layer).
    with open(norm_csv, newline='') as handle:
        rows = csv.reader(handle)
        header = next(rows)
        first = next(rows)
    index_col = '__cell_ID__'
    if len(first) == len(header) + 1:
        genes = header
    elif len(first) == len(header):
        genes = header[1:]
    else:
        raise ValueError(f"{norm_csv}: {len(header)} header fields, {len(first)} fields in the first row")
    if len(set(genes)) != len(genes):
        raise ValueError(f"duplicated gene names in the header of {norm_csv}")
    keep = [c for c in genes if normalize_gene_name(str(c)) in hvg_genes]
    if len(keep) != len(hvg_genes):
        found = {normalize_gene_name(str(c)) for c in keep}
        missing = sorted(hvg_genes - found)
        raise ValueError(f"{len(missing)} genes of the HVG mask are not columns of "
                         f"{norm_csv}: {missing[:10]}")
    dtypes = {c: np.float32 for c in keep}
    dtypes[index_col] = str
    ids, parts, n_nan = [], [], 0
    reader = pd.read_csv(norm_csv, header=None, skiprows=1, names=[index_col] + genes,
                         usecols=[index_col] + keep, dtype=dtypes, chunksize=chunksize)
    for chunk in reader:
        ids.append(chunk[index_col].to_numpy())
        values = chunk[keep].to_numpy(dtype=np.float32)
        nan = np.isnan(values)
        if nan.any():
            n_nan += int(nan.sum())
            values[nan] = 0.0
        if not np.isfinite(values).all():
            raise ValueError(f"infinite values in {norm_csv}")
        parts.append(values)
    X = np.concatenate(parts, axis=0)
    del parts
    return np.concatenate(ids), list(keep), X, n_nan


def read_metadata(metadata_csv, cell_ids):
    """Centroids in micrometres and FOV identity, aligned with cell_ids."""
    header = pd.read_csv(metadata_csv, nrows=0)
    index_col = header.columns[0]
    need = ['x_global_um', 'y_global_um']
    for col in need:
        if col not in header.columns:
            raise ValueError(f"column {col} missing in {metadata_csv}")
    cols = [index_col] + need + (['fov'] if 'fov' in header.columns else [])
    meta = pd.read_csv(metadata_csv, usecols=cols, dtype={index_col: str})
    meta = meta.set_index(index_col)
    meta.index = meta.index.astype(str)
    missing = pd.Index(cell_ids).difference(meta.index)
    if len(missing):
        raise ValueError(f"{len(missing)} cells of the layer are not in {metadata_csv}")
    meta = meta.loc[cell_ids]
    if 'fov' not in meta.columns:
        meta['fov'] = np.nan
    return meta


def assign_regions(meta, annotation_path, he_alignment, pixel_size):
    """
    Region label per cell with the pipeline's own assignment
    (utils.data_loader.load_tissue_annotations: point-in-polygon through a
    Shapely STRtree for GeoJSON, a merge on the cell ID for CSV).
    Unlabelled cells get 'None'.
    """
    import types
    import anndata
    from data_loader import load_tissue_annotations

    obs = pd.DataFrame({'x_global_um': meta['x_global_um'].to_numpy(),
                        'y_global_um': meta['y_global_um'].to_numpy()},
                       index=pd.Index(meta.index.astype(str)))
    shim = types.SimpleNamespace(tables={'filtered': anndata.AnnData(obs=obs)})
    load_tissue_annotations(shim, annotation_path, he_alignment or None, pixel_size)
    obs = shim.tables['filtered'].obs
    if 'tissue_annotations' not in obs.columns:
        raise ValueError(f"no region label could be read from {annotation_path}")
    region = obs['tissue_annotations'].astype(object)
    region = region.where(region.notna(), UNLABELLED).astype(str)
    region = region.replace({'': UNLABELLED, 'nan': UNLABELLED})
    return region.to_numpy()


def load_or_assign_regions(args, meta):
    """The per-cell region labels, written once per dataset and reused by every layer."""
    path = os.path.join(args.output_dir, f"{args.dataset_name}_cell_regions.csv")
    if os.path.exists(path):
        saved = pd.read_csv(path, dtype=str, keep_default_na=False).set_index('cell_ID')
        if pd.Index(meta.index).isin(saved.index).all():
            return saved.loc[meta.index, 'region'].to_numpy()
        log("  the saved region file does not cover the cells of this layer: reassigning")
    region = assign_regions(meta, args.tissue_annotation, args.he_alignment, args.pixel_size)
    out = pd.DataFrame({'cell_ID': meta.index, 'region': region})
    if not os.path.exists(path):
        atomic_write_csv(out, path, index=False)
    return region


# ============================================================================
# BANKSY MATRIX AND PCA
# ============================================================================

def banksy_weights(coords, k_geom, max_m):
    """The spatial weight graphs of pybanksy, one per azimuthal order m = 0 .. max_m."""
    import anndata
    from banksy.initialize_banksy import initialize_banksy

    adata = anndata.AnnData(obs=pd.DataFrame(index=np.arange(coords.shape[0]).astype(str)))
    adata.obsm['coord_xy'] = np.asarray(coords, dtype=np.float64)
    banksy_dict = initialize_banksy(
        adata, ('x', 'y', 'coord_xy'), num_neighbours=k_geom,
        nbr_weight_decay=DECAY, max_m=max_m, plt_edge_hist=False,
        plt_nbr_weights=False, plt_agf_angles=False, plt_theta=False)
    weights = banksy_dict[DECAY]['weights']
    for m, graph in weights.items():
        if not np.isfinite(graph.data).all():
            raise ValueError(f"non-finite spatial weights at m = {m} "
                             "(cells with identical coordinates?)")
    return weights


def neighbour_blocks(X, weights, max_m, col_chunk=256):
    """
    The blocks of the BANKSY matrix before scaling: [own expression,
    neighbour mean, azimuthal Gabor filter terms], each cells x genes, single
    precision.

    Same values as banksy.embed_banksy.create_nbr_matrix as
    generate_banksy_matrix calls it in pybanksy 1.3.4: the neighbour mean is
    W_0 X and the term of order m is |W_m X| with the complex weights W_m
    (generate_banksy_matrix passes its variance_balance argument, False, in
    the position of `center`, so the neighbourhood is not centred).
    """
    blocks = [X]
    w0 = weights[0].astype(np.float32)
    blocks.append(np.asarray(w0 @ X, dtype=np.float32))
    for m in range(1, max_m + 1):
        wm = weights[m].astype(np.complex64)
        out = np.empty(X.shape, dtype=np.float32)
        for start in range(0, X.shape[1], col_chunk):
            cols = slice(start, min(start + col_chunk, X.shape[1]))
            out[:, cols] = np.abs(wm @ np.ascontiguousarray(X[:, cols]))
        blocks.append(out)
    return blocks


def block_scale_factors(lam, n_blocks):
    """
    The weight of each block, as banksy.main.concatenate_all: the own
    expression gets sqrt(1 - lambda); the neighbour blocks share lambda, each
    higher order with half the squared weight of the previous one.
    """
    num_k = n_blocks - 1
    squared = np.zeros(n_blocks)
    squared[0] = 1.0 - lam
    if num_k > 0:
        denom = sum(1.0 / 2 ** (k + 1) for k in range(num_k))
        for k in range(num_k):
            squared[k + 1] = 1.0 / 2 ** (k + 1) / denom * lam
    return np.sqrt(squared)


def column_moments(block, row_chunk=65536):
    """Mean and population standard deviation per column, in double precision."""
    n = block.shape[0]
    total = np.zeros(block.shape[1])
    total_sq = np.zeros(block.shape[1])
    for start in range(0, n, row_chunk):
        chunk = block[start:start + row_chunk].astype(np.float64)
        total += chunk.sum(axis=0)
        total_sq += np.square(chunk).sum(axis=0)
    mean = total / n
    mean_sq = total_sq / n
    var = mean_sq - np.square(mean)
    # A column without variance is a column of zeros after z-scoring, as
    # banksy.main.zscore returns it (0/0 replaced by 0).
    flat = var <= 1e-12 * np.maximum(mean_sq, 1e-300)
    std = np.sqrt(np.where(flat, 1.0, var))
    return mean, std, flat


class ZScoredBlocks:
    """The z-scored blocks side by side, served in row chunks without a second copy."""

    def __init__(self, blocks):
        self.blocks = blocks
        self.n = blocks[0].shape[0]
        self.g = blocks[0].shape[1]
        self.p = self.g * len(blocks)
        moments = [column_moments(b) for b in blocks]
        self.mean = [m[0].astype(np.float32) for m in moments]
        self.inv_std = [np.where(m[2], 0.0, 1.0 / m[1]).astype(np.float32) for m in moments]
        self.n_flat = [int(m[2].sum()) for m in moments]
        self.row_chunk = int(max(1024, min(65536, 384e6 // (4 * self.p))))

    def chunk(self, start, stop, n_blocks=None):
        use = self.blocks if n_blocks is None else self.blocks[:n_blocks]
        out = np.empty((stop - start, self.g * len(use)), dtype=np.float32)
        for b, block in enumerate(use):
            view = out[:, b * self.g:(b + 1) * self.g]
            np.subtract(block[start:stop], self.mean[b], out=view)
            view *= self.inv_std[b]
        return out

    def gram(self):
        """Z'Z of the centred z-scored matrix, accumulated in double precision."""
        gram = np.zeros((self.p, self.p))
        col_sum = np.zeros(self.p)
        for start in range(0, self.n, self.row_chunk):
            z = self.chunk(start, min(start + self.row_chunk, self.n))
            gram += z.T @ z
            col_sum += z.sum(axis=0, dtype=np.float64)
        gram -= np.outer(col_sum, col_sum) / self.n
        return gram

    def project(self, loadings, n_blocks=None):
        """Scores Z @ loadings, centred, single precision."""
        loadings = np.ascontiguousarray(loadings, dtype=np.float32)
        scores = np.empty((self.n, loadings.shape[1]), dtype=np.float32)
        for start in range(0, self.n, self.row_chunk):
            stop = min(start + self.row_chunk, self.n)
            scores[start:stop] = self.chunk(start, stop, n_blocks) @ loadings
        scores -= scores.mean(axis=0, dtype=np.float64).astype(np.float32)
        return scores


def pca_from_gram(gram, scale, n_obs, n_pcs):
    """
    Exact PCA of the column-scaled matrix Z diag(scale) from the Gram matrix
    Z'Z: the leading eigenvectors of its covariance, signs fixed as
    scikit-learn fixes them (largest absolute loading positive).
    Returns (loadings to apply to Z, explained variance).
    """
    from scipy.linalg import eigh

    p = gram.shape[0]
    n_comps = int(min(n_pcs, p - 1, n_obs - 1))
    cov = gram * scale[:, None]
    cov *= scale[None, :]
    cov /= (n_obs - 1)
    values, vectors = eigh(cov, subset_by_index=[p - n_comps, p - 1])
    values = values[::-1]
    vectors = vectors[:, ::-1]
    signs = np.sign(vectors[np.argmax(np.abs(vectors), axis=0), np.arange(n_comps)])
    signs[signs == 0] = 1.0
    vectors = vectors * signs
    return vectors * scale[:, None], values


def embeddings_lean(X, coords, lambdas, k_geom, max_m, n_pcs, timer):
    """PCA embedding of the BANKSY matrix of each lambda (lambda 0: own expression only)."""
    with timer('banksy_graph'):
        weights = banksy_weights(coords, k_geom, max_m) if any(l > 0 for l in lambdas) else None
    with timer('banksy_matrix'):
        if weights is not None:
            blocks = neighbour_blocks(X, weights, max_m)
        else:
            blocks = [X]
        del weights
        z = ZScoredBlocks(blocks)
        log(f"  BANKSY blocks: {len(blocks)} x ({z.n:,} cells x {z.g:,} genes), "
            f"columns without variance per block: {z.n_flat}")
    with timer('pca_gram'):
        gram = z.gram()
    out = {}
    for lam in lambdas:
        with timer(f'pca_lambda{fmt(lam)}'):
            if lam == 0:
                # pybanksy's non-spatial matrix: the z-scored own expression alone
                loadings, var = pca_from_gram(gram[:z.g, :z.g], np.ones(z.g), z.n, n_pcs)
                out[lam] = z.project(loadings, n_blocks=1)
            else:
                scale = np.repeat(block_scale_factors(lam, len(blocks)), z.g)
                loadings, var = pca_from_gram(gram, scale, z.n, n_pcs)
                out[lam] = z.project(loadings)
            log(f"  lambda {fmt(lam)}: {out[lam].shape[1]} PCs, variance of PC1 {var[0]:.3f}, "
                f"of the last {var[-1]:.3f}")
    return out


def embeddings_pybanksy(X, coords, lambdas, k_geom, max_m, n_pcs, seed, timer):
    """Reference engine: generate_banksy_matrix and sklearn PCA, in double precision."""
    import anndata
    from banksy.initialize_banksy import initialize_banksy
    from banksy.embed_banksy import generate_banksy_matrix
    from banksy.main import concatenate_all
    from sklearn.decomposition import PCA

    adata = anndata.AnnData(X=np.asarray(X, dtype=np.float64))
    adata.obsm['coord_xy'] = np.asarray(coords, dtype=np.float64)
    spatial = [l for l in lambdas if l > 0]
    matrices = {}
    if spatial:
        with timer('banksy_graph'):
            banksy_dict = initialize_banksy(
                adata, ('x', 'y', 'coord_xy'), num_neighbours=k_geom,
                nbr_weight_decay=DECAY, max_m=max_m, plt_edge_hist=False,
                plt_nbr_weights=False, plt_agf_angles=False, plt_theta=False)
        with timer('banksy_matrix'):
            banksy_dict, _ = generate_banksy_matrix(adata, banksy_dict, spatial, max_m,
                                                    verbose=False)
        for lam in spatial:
            matrices[lam] = banksy_dict[DECAY][lam]['adata'].X
    out = {}
    for lam in lambdas:
        with timer(f'pca_lambda{fmt(lam)}'):
            matrix = matrices[lam] if lam > 0 else concatenate_all([adata.X], 0, adata=adata).X
            matrix = np.asarray(matrix)
            n_comps = int(min(n_pcs, matrix.shape[1] - 1, matrix.shape[0] - 1))
            out[lam] = PCA(n_components=n_comps, random_state=seed) \
                .fit_transform(matrix).astype(np.float32)
    return out


# ============================================================================
# CLUSTERING (the stack of hvg_benchmark.leiden_from_pca)
# ============================================================================

def knn_graph(embedding, k, workers=1):
    """
    The weighted kNN graph hvg_benchmark.leiden_from_pca builds on a PCA
    embedding (cKDTree, weights exp(-distance), undirected with the larger
    weight kept), built once so that several resolutions share it.
    """
    import igraph as ig
    from scipy.spatial import cKDTree

    n_cells = embedding.shape[0]
    tree = cKDTree(embedding)
    distances, indices = tree.query(embedding, k=k + 1, workers=workers)
    distances = distances[:, 1:]
    indices = indices[:, 1:]
    sources = np.repeat(np.arange(n_cells), k)
    edges = np.column_stack((sources, indices.ravel()))
    graph = ig.Graph(n=n_cells, edges=edges, directed=True)
    graph.es['weight'] = np.exp(-distances.ravel())
    return graph.as_undirected(combine_edges='max')


def leiden_partition(graph, resolution, seed):
    import leidenalg

    partition = leidenalg.find_partition(
        graph, leidenalg.RBConfigurationVertexPartition,
        weights='weight', resolution_parameter=resolution, seed=seed)
    return np.array(partition.membership, dtype=np.int32)


# ============================================================================
# DIAGNOSTICS
# ============================================================================

def enrichment(niche, region):
    """
    Diagnostic (i) on the labelled cells. Returns the count table n_kr, the
    log2 enrichment table log2(n_kr N / (n_k n_r)) (-inf where n_kr is 0), the
    NMI between niche and region labels, and the mean over regions of the
    largest log2 enrichment of any niche in that region.
    """
    from sklearn.metrics import normalized_mutual_info_score

    counts = pd.crosstab(pd.Series(niche, name='niche'), pd.Series(region, name='region'))
    n_total = counts.to_numpy().sum()
    n_k = counts.sum(axis=1).to_numpy(dtype=float)
    n_r = counts.sum(axis=0).to_numpy(dtype=float)
    with np.errstate(divide='ignore'):
        log2e = np.log2(counts.to_numpy(dtype=float) * n_total / np.outer(n_k, n_r))
    log2e = pd.DataFrame(log2e, index=counts.index, columns=counts.columns)
    nmi = float(normalized_mutual_info_score(region, niche))
    max_enrichment = float(log2e.max(axis=0).mean())
    return counts, log2e, nmi, max_enrichment


def chaos_score(coords, labels):
    """
    Diagnostic (ii), the spatial chaos score as SpatialPCA's fx_CHAOS computes
    it: the coordinates are centred and divided by their standard deviation
    per axis (R's scale()), every cell contributes the distance to its nearest
    neighbour within its own niche (a niche of one cell contributes nothing),
    and the sum is divided by the number of cells. Lower is more continuous.
    """
    from scipy.spatial import cKDTree

    coords = np.asarray(coords, dtype=np.float64)
    scaled = (coords - coords.mean(axis=0)) / coords.std(axis=0, ddof=1)
    labels = np.asarray(labels)
    order = np.argsort(labels, kind='stable')
    bounds = np.flatnonzero(np.diff(labels[order])) + 1
    total = 0.0
    for idx in np.split(order, bounds):
        if idx.size < 2:
            continue
        points = scaled[idx]
        distances, _ = cKDTree(points).query(points, k=2)
        total += float(distances[:, 1].sum())
    return total / labels.size


def nmi_fov_within_regions(niche, fov, region):
    """
    Diagnostic (iv) on the labelled cells: for each region spanning at least
    two FOVs, NMI(niche, FOV) on its cells. Returns the per-region table and
    the mean weighted by the number of cells of the eligible regions.
    """
    from sklearn.metrics import normalized_mutual_info_score

    rows = []
    frame = pd.DataFrame({'niche': niche, 'fov': fov, 'region': region})
    for name, sub in frame.groupby('region', sort=True):
        n_fovs = sub['fov'].nunique()
        value = float(normalized_mutual_info_score(sub['fov'], sub['niche'])) \
            if n_fovs >= 2 else np.nan
        rows.append({'region': name, 'n_cells': len(sub), 'n_fovs': int(n_fovs),
                     'eligible': bool(n_fovs >= 2), 'nmi_niche_fov': value})
    table = pd.DataFrame(rows)
    eligible = table[table['eligible']]
    if len(eligible) == 0:
        return table, np.nan, 0
    weighted = float(np.average(eligible['nmi_niche_fov'], weights=eligible['n_cells']))
    return table, weighted, int(len(eligible))


# ============================================================================
# PER-LAYER DRIVER
# ============================================================================

class StepTimer:
    """Wall time and peak resident memory per step, appended to a JSON-lines file."""

    def __init__(self, path, layer):
        self.path = path
        self.layer = layer
        self.attempt = int(os.environ.get('SLURM_RESTART_COUNT', '0') or 0)

    def __call__(self, step):
        return _Step(self, step)

    def record(self, step, seconds):
        row = {'layer': self.layer, 'step': step, 'wall_seconds': round(seconds, 3),
               'peak_rss_gb': round(peak_rss_gb(), 3), 'attempt': self.attempt,
               'job_id': os.environ.get('SLURM_JOB_ID', '')}
        with open(self.path, 'a') as handle:
            handle.write(json.dumps(row) + '\n')
        log(f"  step {step}: {seconds:.1f} s, peak RSS {row['peak_rss_gb']:.2f} GB")


class _Step:
    def __init__(self, timer, step):
        self.timer, self.step = timer, step

    def __enter__(self):
        self.start = time.perf_counter()
        return self

    def __exit__(self, exc_type, exc, tb):
        if exc_type is None:
            self.timer.record(self.step, time.perf_counter() - self.start)
        return False


def labels_path(args, lam, res):
    return os.path.join(args.output_dir,
                        f"{args.dataset_name}_niche_labels_{args.layer}_{setting_tag(lam, res)}.csv")


def run_layer(args):
    lambdas = sorted(set(args.lambdas) | ({0.0} if args.nonspatial_baseline else set()))
    resolutions = sorted(set(args.resolutions))
    settings = [(lam, res) for lam in lambdas for res in resolutions]
    ckpt = os.path.join(args.output_dir, 'checkpoints', args.layer)
    os.makedirs(ckpt, exist_ok=True)
    timer = StepTimer(os.path.join(ckpt, 'timing.jsonl'), args.layer)
    use_regions = bool(args.tissue_annotation) and not args.regions_are_computational
    if args.regions_are_computational:
        regions_note = 'region labels are computational: diagnostics (i) and (iv) not computed'
    elif not args.tissue_annotation:
        regions_note = 'no region annotation: diagnostics (i) and (iv) not computed'
    else:
        regions_note = ''

    params = {'lambdas': lambdas, 'resolutions': resolutions, 'k_geom': args.k_geom,
              'max_m': args.max_m, 'n_pcs': args.n_pcs, 'k_leiden': args.k_leiden,
              'seed': args.seed, 'engine': args.engine, 'norm_csv': os.path.abspath(args.norm_csv),
              'hvg_mask': os.path.abspath(args.hvg_mask)}
    params_file = os.path.join(ckpt, 'params.json')
    if os.path.exists(params_file):
        with open(params_file) as handle:
            saved = json.load(handle)
        for key in ('k_geom', 'max_m', 'n_pcs', 'k_leiden', 'seed', 'engine', 'norm_csv', 'hvg_mask'):
            if saved.get(key) != params[key]:
                raise SystemExit(f"checkpoint {ckpt} was written with {key} = {saved.get(key)!r}, "
                                 f"this call has {params[key]!r}: use another --output_dir")
    with open(params_file, 'w') as handle:
        json.dump(params, handle, indent=1)

    def record_path(lam, res):
        return os.path.join(ckpt, f"partition_{setting_tag(lam, res)}.json")

    def emb_path(lam):
        return os.path.join(ckpt, f"pca_lambda{fmt(lam)}.npy")

    def replicate_path(lam, res, seed):
        return os.path.join(ckpt, f"seedrep_{setting_tag(lam, res)}_seed{seed}.json")

    todo = [s for s in settings
            if not (os.path.exists(labels_path(args, *s)) and os.path.exists(record_path(*s)))]
    replicate_seeds = [args.seed + i for i in range(1, args.seed_replicates + 1)]
    todo_rep = [(lam, res, seed) for lam, res in settings for seed in replicate_seeds
                if not os.path.exists(replicate_path(lam, res, seed))]
    log(f"{args.dataset_name} / {args.layer}: {len(settings)} settings, {len(todo)} to compute, "
        f"{len(todo_rep)} seed replicates to compute")

    cells_file = os.path.join(ckpt, 'cell_ids.txt')
    info_file = os.path.join(ckpt, 'layer_info.json')
    cell_ids, info, X = None, {}, None
    if os.path.exists(cells_file) and os.path.exists(info_file):
        with open(cells_file) as handle:
            cell_ids = np.array(handle.read().splitlines(), dtype=object)
        with open(info_file) as handle:
            info = json.load(handle)

    need_lams = sorted({lam for lam, _ in todo} | {lam for lam, _, _ in todo_rep})
    missing_emb = [lam for lam in need_lams if not os.path.exists(emb_path(lam))]
    if missing_emb or cell_ids is None:
        with timer('read_layer'):
            hvg = read_hvg_genes(args.hvg_mask, args.layer)
            cell_ids, genes, X, n_nan = read_layer(args.norm_csv, hvg)
            info = {'n_cells': int(X.shape[0]), 'n_genes': int(X.shape[1]), 'nan_replaced': int(n_nan)}
            log(f"  layer {args.layer}: {X.shape[0]:,} cells x {X.shape[1]:,} HVGs, "
                f"{n_nan:,} NaN replaced by 0")
        tmp = f"{cells_file}.tmp{os.getpid()}"
        with open(tmp, 'w') as handle:
            handle.write('\n'.join(str(c) for c in cell_ids) + '\n')
        os.replace(tmp, cells_file)
        with open(info_file, 'w') as handle:
            json.dump(info, handle)

    with timer('read_metadata'):
        meta = read_metadata(args.metadata_csv, cell_ids)
        coords = meta[['x_global_um', 'y_global_um']].to_numpy(dtype=np.float64)
        fov = meta['fov'].astype(str).to_numpy()
    region, labelled = None, None
    if use_regions:
        with timer('assign_regions'):
            region = load_or_assign_regions(args, meta)
            labelled = region != UNLABELLED
            log(f"  regions: {int(labelled.sum()):,} of {labelled.size:,} cells labelled, "
                f"{len(set(region[labelled]))} region labels")

    embeddings = {}
    if missing_emb:
        if args.engine == 'lean':
            new = embeddings_lean(X, coords, missing_emb, args.k_geom, args.max_m, args.n_pcs, timer)
        else:
            new = embeddings_pybanksy(X, coords, missing_emb, args.k_geom, args.max_m,
                                      args.n_pcs, args.seed, timer)
        for lam, emb in new.items():
            tmp = f"{emb_path(lam)}.tmp{os.getpid()}.npy"
            np.save(tmp, emb)
            os.replace(tmp, emb_path(lam))
            embeddings[lam] = emb
    del X

    for lam in need_lams:
        emb = embeddings.pop(lam, None)
        if emb is None:
            emb = np.load(emb_path(lam))
        if emb.shape[0] != len(cell_ids):
            raise SystemExit(f"embedding {emb_path(lam)} has {emb.shape[0]} rows, "
                             f"the layer has {len(cell_ids)} cells")
        with timer(f'knn_lambda{fmt(lam)}'):
            graph = knn_graph(emb, args.k_leiden, workers=args.n_threads)
        del emb
        for res in resolutions:
            tag = setting_tag(lam, res)
            seeds = [seed for l, r, seed in todo_rep if l == lam and r == res]
            if (lam, res) not in todo:
                if seeds:
                    main = pd.read_csv(labels_path(args, lam, res))['niche'].to_numpy()
                    seed_replicates(graph, main, lam, res, seeds, args.seed, replicate_path, timer)
                continue
            with timer(f'leiden_{tag}'):
                niche = leiden_partition(graph, res, args.seed)
            record = {'lambda': lam, 'resolution': res, 'n_niches': int(niche.max() + 1)}
            with timer(f'diagnostics_{tag}'):
                record['chaos'] = chaos_score(coords, niche)
                if use_regions:
                    counts, log2e, nmi, max_enr = enrichment(niche[labelled], region[labelled])
                    prefix = os.path.join(args.output_dir, f"{args.dataset_name}_niche_")
                    atomic_write_csv(log2e, f"{prefix}enrichment_{args.layer}_{tag}.csv")
                    atomic_write_csv(counts, f"{prefix}counts_{args.layer}_{tag}.csv")
                    table, nmi_fov, n_eligible = nmi_fov_within_regions(
                        niche[labelled], fov[labelled], region[labelled])
                    record.update({
                        'nmi_region': nmi, 'max_enrichment': max_enr,
                        'nmi_fov_region': nmi_fov, 'n_regions_eligible': n_eligible,
                        'n_regions': int(counts.shape[1]),
                        'n_labelled_cells': int(labelled.sum()),
                        'n_niches_labelled': int(counts.shape[0]),
                        'fov_nmi_table': table.to_dict(orient='records')})
            atomic_write_csv(pd.DataFrame({'cell_ID': cell_ids, 'niche': niche}),
                             labels_path(args, lam, res), index=False)
            tmp = f"{record_path(lam, res)}.tmp{os.getpid()}"
            with open(tmp, 'w') as handle:
                json.dump(record, handle)
            os.replace(tmp, record_path(lam, res))
            if seeds:
                seed_replicates(graph, niche, lam, res, seeds, args.seed, replicate_path, timer)
        del graph

    with timer('summary'):
        write_layer_summary(args, settings, record_path, info, regions_note, ckpt)
    timing = pd.read_json(timer.path, lines=True)
    atomic_write_csv(timing, os.path.join(
        args.output_dir, f"{args.dataset_name}_niche_timing_{args.layer}.csv"), index=False)
    log(f"done: {args.dataset_name} / {args.layer}, peak RSS {peak_rss_gb():.2f} GB")


def seed_replicates(graph, main, lam, res, seeds, main_seed, replicate_path, timer):
    """Cluster the same graph with further Leiden seeds; ARI of each with the main partition."""
    from sklearn.metrics import adjusted_rand_score

    for seed in seeds:
        with timer(f"seedrep_{setting_tag(lam, res)}_seed{seed}"):
            replicate = leiden_partition(graph, res, seed)
            record = {'lambda': lam, 'resolution': res, 'seed_main': main_seed, 'seed_replicate': seed,
                      'n_niches_main': int(main.max() + 1),
                      'n_niches_replicate': int(replicate.max() + 1),
                      'ari': float(adjusted_rand_score(main, replicate))}
        tmp = f"{replicate_path(lam, res, seed)}.tmp{os.getpid()}"
        with open(tmp, 'w') as handle:
            json.dump(record, handle)
        os.replace(tmp, replicate_path(lam, res, seed))


def write_layer_summary(args, settings, record_path, info, regions_note, ckpt):
    """The summary table, the per-region FOV table and the parameter-stability profile."""
    from sklearn.metrics import adjusted_rand_score

    replicates = []
    for path in sorted(glob(os.path.join(ckpt, 'seedrep_*.json'))):
        with open(path) as handle:
            replicates.append(json.load(handle))
    replicates = pd.DataFrame(replicates)
    if len(replicates):
        replicates.insert(0, 'layer', args.layer)
        replicates.insert(0, 'dataset', args.dataset_name)
        atomic_write_csv(replicates.sort_values(['lambda', 'resolution', 'seed_replicate']),
                         os.path.join(args.output_dir,
                                      f"{args.dataset_name}_niche_seed_replicates_{args.layer}.csv"),
                         index=False)

    def replicate_ari(lam, res):
        if not len(replicates):
            return np.nan, 0
        hit = replicates[(replicates['lambda'] == lam) & (replicates['resolution'] == res)]
        return (float(hit['ari'].mean()), int(len(hit))) if len(hit) else (np.nan, 0)

    labels = {s: pd.read_csv(labels_path(args, *s), dtype={'cell_ID': str})['niche'].to_numpy()
              for s in settings}
    lambdas = sorted({lam for lam, _ in settings})
    resolutions = sorted({res for _, res in settings})
    stability = []
    for lam in lambdas:
        for res_a, res_b in zip(resolutions[:-1], resolutions[1:]):
            stability.append({'comparison': 'adjacent_resolution', 'lambda_a': lam,
                              'resolution_a': res_a, 'lambda_b': lam, 'resolution_b': res_b,
                              'ari': adjusted_rand_score(labels[(lam, res_a)], labels[(lam, res_b)])})
    for res in resolutions:
        for lam_a, lam_b in zip(lambdas[:-1], lambdas[1:]):
            stability.append({'comparison': 'adjacent_lambda', 'lambda_a': lam_a,
                              'resolution_a': res, 'lambda_b': lam_b, 'resolution_b': res,
                              'ari': adjusted_rand_score(labels[(lam_a, res)], labels[(lam_b, res)])})
    stability = pd.DataFrame(stability)
    if len(stability):
        stability.insert(0, 'layer', args.layer)
        stability.insert(0, 'dataset', args.dataset_name)
    prefix = os.path.join(args.output_dir, f"{args.dataset_name}_niche_")
    atomic_write_csv(stability, f"{prefix}stability_{args.layer}.csv", index=False)

    def adjacent(kind, lam, res):
        if not len(stability):
            return np.nan
        hit = stability[(stability['comparison'] == kind) & (stability['lambda_a'] == lam)
                        & (stability['resolution_a'] == res)]
        return float(hit['ari'].iloc[0]) if len(hit) else np.nan

    rows, fov_rows = [], []
    for lam, res in settings:
        with open(record_path(lam, res)) as handle:
            record = json.load(handle)
        for item in record.pop('fov_nmi_table', []):
            fov_rows.append({'dataset': args.dataset_name, 'layer': args.layer,
                             'lambda': lam, 'resolution': res, **item})
        rows.append({
            'dataset': args.dataset_name, 'layer': args.layer, 'lambda': lam, 'resolution': res,
            'n_cells': info.get('n_cells'), 'n_genes': info.get('n_genes'),
            'n_niches': record['n_niches'], 'chaos': record['chaos'],
            'nmi_region': record.get('nmi_region', np.nan),
            'max_enrichment': record.get('max_enrichment', np.nan),
            'nmi_fov_region': record.get('nmi_fov_region', np.nan),
            'n_regions_eligible': record.get('n_regions_eligible', np.nan),
            'n_regions': record.get('n_regions', np.nan),
            'n_labelled_cells': record.get('n_labelled_cells', np.nan),
            'n_niches_labelled': record.get('n_niches_labelled', np.nan),
            'ari_next_resolution': adjacent('adjacent_resolution', lam, res),
            'ari_next_lambda': adjacent('adjacent_lambda', lam, res),
            'ari_seed_replicate': replicate_ari(lam, res)[0],
            'n_seed_replicates': replicate_ari(lam, res)[1],
            'nan_replaced': info.get('nan_replaced'),
            'k_geom': args.k_geom, 'max_m': args.max_m, 'n_pcs': args.n_pcs,
            'k_leiden': args.k_leiden, 'seed': args.seed, 'engine': args.engine,
            'regions_note': regions_note})
    atomic_write_csv(pd.DataFrame(rows), f"{prefix}summary_{args.layer}.csv", index=False)
    if fov_rows:
        atomic_write_csv(pd.DataFrame(fov_rows), f"{prefix}fov_nmi_{args.layer}.csv", index=False)


# ============================================================================
# PAIRWISE ARI BETWEEN LAYERS (diagnostic iii)
# ============================================================================

LABELS_PATTERN = re.compile(r"_niche_labels_(?P<layer>.+)_lambda(?P<lam>[0-9.]+)_res(?P<res>[0-9.]+)\.csv$")


def find_label_files(labels_dir, dataset_name):
    """{(lambda, resolution): {layer: path}} for the label files of a dataset."""
    found = {}
    for path in sorted(glob(os.path.join(labels_dir, f"{dataset_name}_niche_labels_*.csv"))):
        match = LABELS_PATTERN.search(os.path.basename(path))
        if match:
            key = (float(match['lam']), float(match['res']))
            found.setdefault(key, {})[match['layer']] = path
    return found


def pairwise_ari(paths):
    """
    Square ARI matrix between the layers of one setting on shared cells
    (sklearn adjusted_rand_score, as bin/evaluation/annotation_agreement.py).
    """
    from sklearn.metrics import adjusted_rand_score

    layers = sorted(paths)
    series = {}
    for layer in layers:
        frame = pd.read_csv(paths[layer], dtype={'cell_ID': str})
        series[layer] = frame.set_index('cell_ID')['niche']
    matrix = pd.DataFrame(np.eye(len(layers)), index=layers, columns=layers)
    for a, b in combinations(layers, 2):
        s_a, s_b = series[a], series[b]
        if len(s_a) == len(s_b) and (s_a.index.to_numpy() == s_b.index.to_numpy()).all():
            x, y = s_a.to_numpy(), s_b.to_numpy()
        else:
            shared = s_a.index.intersection(s_b.index)
            x, y = s_a.loc[shared].to_numpy(), s_b.loc[shared].to_numpy()
        value = adjusted_rand_score(x, y) if len(x) >= 10 else np.nan
        matrix.loc[a, b] = matrix.loc[b, a] = value
    return matrix


def run_pairwise(args):
    found = find_label_files(args.labels_dir, args.dataset_name)
    if args.pair_lambda is not None and args.pair_resolution is not None:
        found = {k: v for k, v in found.items()
                 if k == (float(args.pair_lambda), float(args.pair_resolution))}
    if not found:
        raise SystemExit(f"no label files for {args.dataset_name} in {args.labels_dir}")
    out_dir = args.output_dir or args.labels_dir
    os.makedirs(out_dir, exist_ok=True)
    for (lam, res), paths in sorted(found.items()):
        if args.layers:
            paths = {k: v for k, v in paths.items() if k in args.layers}
        if len(paths) < 2:
            log(f"  {setting_tag(lam, res)}: fewer than two layers, skipped")
            continue
        matrix = pairwise_ari(paths)
        atomic_write_csv(matrix, os.path.join(
            out_dir, f"{args.dataset_name}_niche_pairwise_ari_{setting_tag(lam, res)}.csv"))
        log(f"  {setting_tag(lam, res)}: {len(paths)} layers")
    # The mean ARI of each layer against the others, from every matrix present
    rows = []
    pattern = re.compile(r"_niche_pairwise_ari_lambda(?P<lam>[0-9.]+)_res(?P<res>[0-9.]+)\.csv$")
    for path in sorted(glob(os.path.join(out_dir, f"{args.dataset_name}_niche_pairwise_ari_*.csv"))):
        match = pattern.search(os.path.basename(path))
        matrix = pd.read_csv(path, index_col=0)
        values = matrix.to_numpy(dtype=float)
        for i, layer in enumerate(matrix.index):
            others = np.delete(values[i], i)
            rows.append({'dataset': args.dataset_name, 'layer': layer,
                         'lambda': float(match['lam']), 'resolution': float(match['res']),
                         'mean_ari_vs_others': float(np.nanmean(others)),
                         'n_other_layers': int(np.isfinite(others).sum())})
    atomic_write_csv(pd.DataFrame(rows), os.path.join(
        out_dir, f"{args.dataset_name}_niche_mean_ari.csv"), index=False)


# ============================================================================
# CLI
# ============================================================================

def float_list(text):
    return [float(v) for v in str(text).split(',') if v.strip() != '']


def build_parser():
    parser = argparse.ArgumentParser(
        description='BISTRO spatial niche identification (BANKSY) and its diagnostics')
    parser.add_argument('--norm_csv', help='normalized layer, cells x genes CSV')
    parser.add_argument('--layer', help='layer name, a column of the HVG mask')
    parser.add_argument('--hvg_mask', help='top_<fraction>_selected_hvg_per_method.csv')
    parser.add_argument('--metadata_csv', help='cell metadata with x_global_um, y_global_um, fov')
    parser.add_argument('--tissue_annotation', default='', help='region annotation (GeoJSON or CSV)')
    parser.add_argument('--he_alignment', default='', help='3x3 affine CSV for GeoJSON polygons')
    parser.add_argument('--pixel_size', type=float, default=0.2125)
    parser.add_argument('--regions_are_computational', type=str2bool, default=False,
                        help='true when the region labels are BANKSY-derived or vendor-computed: '
                             'diagnostics (i) and (iv) are then not computed')
    parser.add_argument('--lambdas', type=float_list, default=[0.2, 0.8])
    parser.add_argument('--resolutions', type=float_list, default=[0.5, 0.8, 1.0])
    parser.add_argument('--k_geom', type=int, default=15)
    parser.add_argument('--n_pcs', type=int, default=20)
    parser.add_argument('--max_m', type=int, default=1)
    parser.add_argument('--k_leiden', type=int, default=15,
                        help='neighbours of the clustering graph on the PCA embedding')
    parser.add_argument('--nonspatial_baseline', type=str2bool, default=False,
                        help='also cluster the own expression alone (lambda 0)')
    parser.add_argument('--seed', type=int, default=1234)
    parser.add_argument('--seed_replicates', type=int, default=0,
                        help='further Leiden seeds (seed + 1, ...) per setting on the same graph; '
                             'the ARI of each with the main partition is written')
    parser.add_argument('--engine', choices=['lean', 'pybanksy'], default='lean')
    parser.add_argument('--n_threads', type=int,
                        default=int(os.environ.get('SLURM_CPUS_PER_TASK', '1') or 1))
    parser.add_argument('--output_dir', help='output folder (evaluation/niche of the run)')
    parser.add_argument('--dataset_name', required=True)
    parser.add_argument('--pairwise', action='store_true',
                        help='compute the pairwise ARI between layers from the label files')
    parser.add_argument('--labels_dir', help='folder with the label files (--pairwise)')
    parser.add_argument('--layers', type=lambda t: [v for v in t.split(',') if v], default=None,
                        help='restrict --pairwise to these layers')
    parser.add_argument('--lambda', dest='pair_lambda', type=float, default=None)
    parser.add_argument('--resolution', dest='pair_resolution', type=float, default=None)
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.pairwise:
        if not args.labels_dir:
            raise SystemExit('--pairwise needs --labels_dir')
        run_pairwise(args)
        return
    for name in ('norm_csv', 'layer', 'hvg_mask', 'metadata_csv', 'output_dir'):
        if not getattr(args, name):
            raise SystemExit(f"--{name} is required")
    os.makedirs(args.output_dir, exist_ok=True)
    run_layer(args)


if __name__ == '__main__':
    main()
