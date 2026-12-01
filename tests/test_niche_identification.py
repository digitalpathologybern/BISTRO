"""Tests of bin/evaluation/niche_identification.py.

In process, on synthetic data, without network access. FOV stands for field
of view.
"""
import json
import os
import sys

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")
os.environ.setdefault("MPLBACKEND", "Agg")

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
for _sub in ("utils", os.path.join("bin", "evaluation")):
    _path = os.path.join(REPO, _sub)
    if _path not in sys.path:
        sys.path.insert(0, _path)

import numpy as np
import pandas as pd
import pytest

import niche_identification as ni


class NoTimer:
    def __call__(self, step):
        return self

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def synthetic_slide(n_side=40, n_genes=30, seed=0):
    """A square of cells with four spatial quadrants of distinct expression."""
    rng = np.random.default_rng(seed)
    xs, ys = np.meshgrid(np.arange(n_side), np.arange(n_side))
    coords = np.column_stack([xs.ravel(), ys.ravel()]).astype(float) * 10.0
    coords += rng.normal(0, 1.5, coords.shape)
    quadrant = (coords[:, 0] > coords[:, 0].mean()).astype(int) * 2 \
        + (coords[:, 1] > coords[:, 1].mean()).astype(int)
    centres = rng.normal(0, 1.0, (4, n_genes))
    X = centres[quadrant] + rng.normal(0, 1.0, (coords.shape[0], n_genes))
    return coords, X, quadrant


def test_gene_names_follow_the_hvg_mask():
    assert ni.normalize_gene_name("HLA-DRB1") == "HLA.DRB1"
    assert ni.normalize_gene_name("Human_CTNNB1_G34E_ALT:A") == "Human.CTNNB1.G34E.ALT.A"


def test_read_layer_keeps_the_hvg_columns(tmp_path):
    cells = [f"c{i}" for i in range(7)]
    frame = pd.DataFrame({"A": np.arange(7.0), "HLA-B": np.arange(7.0) * 2,
                          "C_1": [np.nan] + [1.0] * 6, "D": 5.0}, index=cells)
    frame.index.name = "rn"
    path = tmp_path / "x_counts_cp10k.csv"
    frame.to_csv(path)
    mask = pd.DataFrame({"cp10k": [True, True, True, False]}, index=["A", "HLA.B", "C.1", "D"])
    mask.to_csv(tmp_path / "mask.csv")
    hvg = ni.read_hvg_genes(str(tmp_path / "mask.csv"), "cp10k")
    ids, genes, X, n_nan = ni.read_layer(str(path), hvg, chunksize=3)
    assert list(ids) == cells
    assert genes == ["A", "HLA-B", "C_1"]
    assert X.dtype == np.float32 and X.shape == (7, 3)
    assert n_nan == 1 and X[0, 2] == 0.0
    np.testing.assert_allclose(X[:, 1], np.arange(7.0) * 2)

    # the layout R writes with row names: a header one field shorter than the rows
    lines = path.read_text().splitlines()
    short = tmp_path / "x_counts_scTransform.csv"
    short.write_text("\n".join([lines[0].split(",", 1)[1]] + lines[1:]) + "\n")
    ids2, genes2, X2, _ = ni.read_layer(str(short), hvg, chunksize=3)
    assert list(ids2) == cells and genes2 == genes
    np.testing.assert_array_equal(X2, X)
    # an unlabelled cell-ID column
    blank = tmp_path / "x_counts_none.csv"
    blank.write_text("\n".join(["," + lines[0].split(",", 1)[1]] + lines[1:]) + "\n")
    ids3, _, X3, _ = ni.read_layer(str(blank), hvg, chunksize=3)
    assert list(ids3) == cells
    np.testing.assert_array_equal(X3, X)


def test_blocks_equal_the_pybanksy_matrix():
    """The lean blocks, scaled, are the matrix of pybanksy's generate_banksy_matrix."""
    import anndata
    from banksy.embed_banksy import generate_banksy_matrix
    from banksy.initialize_banksy import initialize_banksy

    coords, X, _ = synthetic_slide(n_side=25, n_genes=12)
    adata = anndata.AnnData(X=X.astype(np.float64))
    adata.obsm["coord_xy"] = coords
    banksy_dict = initialize_banksy(adata, ("x", "y", "coord_xy"), num_neighbours=15,
                                    nbr_weight_decay="scaled_gaussian", max_m=1,
                                    plt_edge_hist=False, plt_nbr_weights=False,
                                    plt_agf_angles=False, plt_theta=False)
    banksy_dict, _ = generate_banksy_matrix(adata, banksy_dict, [0.2, 0.8], 1, verbose=False)

    weights = ni.banksy_weights(coords, 15, 1)
    blocks = ni.neighbour_blocks(X.astype(np.float32), weights, 1, col_chunk=5)
    z = ni.ZScoredBlocks(blocks)
    full = z.chunk(0, z.n)
    for lam in (0.2, 0.8):
        scale = np.repeat(ni.block_scale_factors(lam, 3), z.g)
        reference = np.asarray(banksy_dict["scaled_gaussian"][lam]["adata"].X)
        assert reference.shape == (z.n, z.p)
        np.testing.assert_allclose(full * scale, reference, atol=2e-4)


def test_lean_pca_equals_sklearn_pca_of_the_pybanksy_matrix():
    coords, X, _ = synthetic_slide(n_side=30, n_genes=20)
    lambdas = [0.0, 0.2, 0.8]
    lean = ni.embeddings_lean(X.astype(np.float32), coords, lambdas, 15, 1, 10, NoTimer())
    stock = ni.embeddings_pybanksy(X, coords, lambdas, 15, 1, 10, 1234, NoTimer())
    for lam in lambdas:
        a, b = lean[lam], stock[lam]
        assert a.shape == b.shape == (X.shape[0], 10)
        # same components up to sign: the distances between cells are the same
        idx = np.random.default_rng(1).choice(X.shape[0], 200, replace=False)
        da = np.linalg.norm(a[idx, None, :] - a[None, idx, :], axis=2)
        db = np.linalg.norm(b[idx, None, :] - b[None, idx, :], axis=2)
        np.testing.assert_allclose(da, db, atol=5e-3)
        np.testing.assert_allclose(a.std(axis=0), b.std(axis=0), rtol=1e-3)


def test_clustering_is_the_pipeline_stack():
    hvg_benchmark = pytest.importorskip("hvg_benchmark")
    rng = np.random.default_rng(3)
    emb = np.concatenate([rng.normal(c, 1.0, (150, 8)) for c in (0.0, 4.0, 8.0)]).astype(np.float32)
    graph = ni.knn_graph(emb, 15)
    for res in (0.5, 1.0):
        ours = ni.leiden_partition(graph, res, 1234)
        theirs = hvg_benchmark.leiden_from_pca(emb, k=15, resolution=res, seed=1234)
        np.testing.assert_array_equal(ours, theirs)


def test_enrichment_by_hand():
    niche = np.array([0, 0, 0, 1, 1, 1, 1, 1])
    region = np.array(["a", "a", "b", "b", "b", "b", "b", "a"])
    counts, log2e, nmi, max_enr = ni.enrichment(niche, region)
    assert counts.loc[0, "a"] == 2 and counts.loc[1, "b"] == 4
    # E(0, a) = 2 * 8 / (3 * 3), E(1, b) = 4 * 8 / (5 * 5)
    assert log2e.loc[0, "a"] == pytest.approx(np.log2(16 / 9))
    assert log2e.loc[1, "b"] == pytest.approx(np.log2(32 / 25))
    assert max_enr == pytest.approx((np.log2(16 / 9) + np.log2(32 / 25)) / 2)
    _, _, nmi_perfect, _ = ni.enrichment(np.array([0, 0, 1, 1]), np.array(["a", "a", "b", "b"]))
    assert nmi_perfect == pytest.approx(1.0)
    _, log2e_zero, _, _ = ni.enrichment(np.array([0, 0, 1, 1]), np.array(["a", "a", "b", "b"]))
    assert np.isneginf(log2e_zero.loc[0, "b"])


def test_chaos_by_hand():
    coords = np.array([[0.0, 0.0], [1.0, 0.0], [3.0, 0.0], [0.0, 2.0], [1.0, 2.0], [9.0, 9.0]])
    labels = np.array([0, 0, 0, 1, 1, 2])
    sd = coords.std(axis=0, ddof=1)
    # niche 0: nearest-neighbour distances 1, 1, 2 along x; niche 1: 1, 1; niche 2: one cell
    expected = (1 + 1 + 2 + 1 + 1) / sd[0] / 6
    assert ni.chaos_score(coords, labels) == pytest.approx(expected)
    # a partition into spatial halves is more continuous than a random one
    coords2, _, quadrant = synthetic_slide()
    shuffled = np.random.default_rng(0).permutation(quadrant)
    assert ni.chaos_score(coords2, quadrant) < ni.chaos_score(coords2, shuffled)


def test_nmi_fov_within_regions():
    niche = np.array([0, 0, 1, 1, 0, 1, 0, 1, 0, 0])
    fov = np.array(["1", "1", "2", "2", "1", "1", "2", "2", "3", "3"])
    region = np.array(["a"] * 4 + ["b"] * 4 + ["c"] * 2)
    table, weighted, n_eligible = ni.nmi_fov_within_regions(niche, fov, region)
    table = table.set_index("region")
    assert n_eligible == 2
    assert table.loc["a", "nmi_niche_fov"] == pytest.approx(1.0)   # niche follows the FOV
    assert table.loc["b", "nmi_niche_fov"] == pytest.approx(0.0)   # independent of the FOV
    assert not table.loc["c", "eligible"]                          # a single FOV
    assert weighted == pytest.approx(0.5)


def _write_inputs(tmp_path, layers=("cp10k", "scran")):
    import geopandas as gpd
    from shapely.geometry import box

    coords, X, quadrant = synthetic_slide(n_side=30, n_genes=24)
    cells = [f"cell_{i}" for i in range(coords.shape[0])]
    genes = [f"G-{j}" for j in range(X.shape[1])]
    rng = np.random.default_rng(5)
    for k, layer in enumerate(layers):
        frame = pd.DataFrame(X + rng.normal(0, 0.3 * k, X.shape), index=cells, columns=genes)
        frame.index.name = "rn"
        frame.to_csv(tmp_path / f"demo_counts_{layer}.csv")
    mask = pd.DataFrame({layer: [True] * 18 + [False] * 6 for layer in layers},
                        index=[g.replace("-", ".") for g in genes])
    mask.to_csv(tmp_path / "top_0.75_selected_hvg_per_method.csv")
    meta = pd.DataFrame({"x_global_um": coords[:, 0], "y_global_um": coords[:, 1],
                         "fov": (coords[:, 0] // 100).astype(int) + 1}, index=cells)
    meta.to_csv(tmp_path / "demo_metadata.csv")
    # two regions drawn in pixels of 0.5 um: left half and upper-right quadrant
    polygons = gpd.GeoDataFrame(
        {"classification": [{"name": "left"}, {"name": "upper right"}]},
        geometry=[box(-20, -20, 290, 620), box(310, 310, 620, 620)])
    polygons.to_file(tmp_path / "regions.geojson", driver="GeoJSON")
    return cells


def _layer_args(tmp_path, layer, out, extra=()):
    return ["--norm_csv", str(tmp_path / f"demo_counts_{layer}.csv"), "--layer", layer,
            "--hvg_mask", str(tmp_path / "top_0.75_selected_hvg_per_method.csv"),
            "--metadata_csv", str(tmp_path / "demo_metadata.csv"),
            "--tissue_annotation", str(tmp_path / "regions.geojson"),
            "--he_alignment", "", "--pixel_size", "0.5",
            "--lambdas", "0.2,0.8", "--resolutions", "0.5,0.8,1.0", "--n_pcs", "10",
            "--nonspatial_baseline", "true", "--seed", "1234",
            "--output_dir", str(out), "--dataset_name", "Demo", *extra]


def test_end_to_end_resume_and_pairwise(tmp_path):
    pytest.importorskip("geopandas")
    cells = _write_inputs(tmp_path)
    out = tmp_path / "niche"
    for layer in ("cp10k", "scran"):
        ni.main(_layer_args(tmp_path, layer, out))

    summary = pd.read_csv(out / "Demo_niche_summary_cp10k.csv")
    assert len(summary) == 9
    assert set(summary["lambda"]) == {0.0, 0.2, 0.8}
    assert (summary["n_genes"] == 18).all() and (summary["n_cells"] == len(cells)).all()
    for column in ("chaos", "nmi_region", "max_enrichment", "nmi_fov_region"):
        assert summary[column].notna().all()
    assert (summary["n_regions"] == 2).all()
    regions = pd.read_csv(out / "Demo_cell_regions.csv", keep_default_na=False)
    assert set(regions["region"]) == {"left", "upper right", "None"}
    # the spatial partitions are more continuous than the non-spatial one
    chaos = summary.set_index(["lambda", "resolution"])["chaos"]
    assert chaos[(0.8, 0.8)] <= chaos[(0.0, 0.8)]
    timing = pd.read_csv(out / "Demo_niche_timing_cp10k.csv")
    assert {"read_layer", "banksy_matrix", "pca_gram", "summary"} <= set(timing["step"])

    # resume: a removed setting is recomputed from the saved embedding, with the same labels
    labels_file = out / "Demo_niche_labels_cp10k_lambda0.8_res0.8.csv"
    before = pd.read_csv(labels_file)
    labels_file.unlink()
    (out / "checkpoints" / "cp10k" / "partition_lambda0.8_res0.8.json").unlink()
    ni.main(_layer_args(tmp_path, "cp10k", out))
    after = pd.read_csv(labels_file)
    pd.testing.assert_frame_equal(before, after)
    timing = pd.read_csv(out / "Demo_niche_timing_cp10k.csv")
    assert (timing["step"] == "read_layer").sum() == 1          # the layer was not read again
    assert (timing["step"] == "leiden_lambda0.8_res0.8").sum() == 2

    # seed replicates are added afterwards from the saved embeddings, without touching the labels
    ni.main(_layer_args(tmp_path, "cp10k", out, extra=["--seed_replicates", "2"]))
    pd.testing.assert_frame_equal(before, pd.read_csv(labels_file))
    reps = pd.read_csv(out / "Demo_niche_seed_replicates_cp10k.csv")
    assert len(reps) == 18 and set(reps["seed_replicate"]) == {1235, 1236}
    assert reps["ari"].between(0, 1).all()
    summary = pd.read_csv(out / "Demo_niche_summary_cp10k.csv")
    assert (summary["n_seed_replicates"] == 2).all() and summary["ari_seed_replicate"].notna().all()
    timing = pd.read_csv(out / "Demo_niche_timing_cp10k.csv")
    assert (timing["step"] == "read_layer").sum() == 1

    # a checkpoint written with other parameters is refused
    with pytest.raises(SystemExit):
        ni.main(_layer_args(tmp_path, "cp10k", out, extra=["--k_geom", "10"]))

    ni.main(["--pairwise", "--labels_dir", str(out), "--dataset_name", "Demo"])
    matrix = pd.read_csv(out / "Demo_niche_pairwise_ari_lambda0.8_res0.8.csv", index_col=0)
    assert list(matrix.index) == ["cp10k", "scran"]
    assert matrix.loc["cp10k", "cp10k"] == 1.0
    assert matrix.loc["cp10k", "scran"] == matrix.loc["scran", "cp10k"]
    mean_ari = pd.read_csv(out / "Demo_niche_mean_ari.csv")
    assert len(mean_ari) == 18 and (mean_ari["n_other_layers"] == 1).all()


def test_computational_regions_disable_the_region_diagnostics(tmp_path):
    _write_inputs(tmp_path, layers=("cp10k",))
    out = tmp_path / "niche"
    ni.main(_layer_args(tmp_path, "cp10k", out, extra=["--regions_are_computational", "true"]))
    summary = pd.read_csv(out / "Demo_niche_summary_cp10k.csv")
    assert summary["nmi_region"].isna().all() and summary["nmi_fov_region"].isna().all()
    assert summary["chaos"].notna().all()
    assert summary["regions_note"].str.contains("computational").all()
    assert not (out / "Demo_cell_regions.csv").exists()
