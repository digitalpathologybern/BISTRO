"""Tests of the phase selection of bin/evaluation/hvg_benchmark.py: Phase 4
alone (--phases 4, the goal metrics of the pipeline) against the full
benchmark (the default); the resume from a checkpoint with an error row; and
the rule of run_BISTRO.nf that restores a published checkpoint.

In process, on synthetic data, without network access. HVG stands for highly
variable gene, AUROC for the area under the receiver operating characteristic
curve. The bootstrap pool of Phase 2a runs on threads here, so that no
process is spawned.
"""
import re
import subprocess
import types
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import hvg_benchmark as hb

LAYER = "cp10k"
N_TYPES, N_MARKERS, N_BACKGROUND = 3, 5, 15

# The columns of a benchmark row, in order, at a fraction below 1.0 and at 1.0
# (Phase 3 does not run at 1.0)
BASE_COLUMNS = ["dataset", "technology", "layer", "normalization",
                "transformation", "hvg_fraction", "n_genes_selected",
                "n_genes_total"]
PHASE2A = ["clustering_stability_median_ari", "clustering_stability_scores",
           "clustering_stability_mc_se"]
PHASE3 = ["phase3_protocol", "phase3_n_cells", "hvg_stability",
          "random_stability_mean", "random_stability_std",
          "random_stability_values", "random_stability_mc_se"]
PHASE4 = ["n_clusters", "spatial_coherence", "marker_auroc_mean"]
COLUMNS = {0.5: BASE_COLUMNS + PHASE2A + PHASE3 + PHASE4,
           1.0: BASE_COLUMNS + PHASE2A + PHASE4}


def _synthetic_run(folder, n_cells=600, seed=7):
    """Cells of three types in three spatial bands, each type with five
    marker genes; the normalized layer, the HVG tables at 0.5 and 1.0 and a
    reference annotation laid out as the pipeline writes them."""
    import anndata as ad
    rng = np.random.default_rng(seed)
    x = rng.uniform(0, 900, n_cells)
    y = rng.uniform(0, 300, n_cells)
    cell_type = np.minimum((x // 300).astype(int), N_TYPES - 1)
    n_genes = N_TYPES * N_MARKERS + N_BACKGROUND
    mean = np.full((n_cells, n_genes), 2.0)
    for t in range(N_TYPES):
        cols = slice(t * N_MARKERS, (t + 1) * N_MARKERS)
        mean[cell_type == t, cols] = 12.0
    counts = rng.poisson(mean).astype(np.float64)
    genes = [f"G-{k}" for k in range(n_genes)]   # a dash, as many panels have
    cells = [f"cell_{i}" for i in range(n_cells)]
    obs = pd.DataFrame({"x_global_um": x, "y_global_um": y,
                        "fov": (x // 100).astype(int)}, index=cells)
    adata = ad.AnnData(X=counts, obs=obs)
    adata.var_names = genes

    (folder / "norm").mkdir()
    layer = pd.DataFrame(counts / counts.sum(axis=1, keepdims=True) * 1e4,
                         index=cells, columns=genes)
    layer.to_csv(folder / "norm" / f"demo_counts_{LAYER}.csv")

    # HVG tables: gene names with '.' for '-', a column per layer
    (folder / "hvg").mkdir()
    dotted = [g.replace("-", ".") for g in genes]
    half = np.zeros(n_genes, dtype=bool)
    half[:N_TYPES * N_MARKERS] = True
    pd.DataFrame({LAYER: half}, index=dotted).to_csv(
        folder / "hvg" / "top_0.5_selected_hvg_per_method.csv")
    pd.DataFrame({LAYER: np.ones(n_genes, dtype=bool)}, index=dotted).to_csv(
        folder / "hvg" / "top_1.0_selected_hvg_per_method.csv")

    reference = folder / "1.0_HVG_none_annotation.csv"
    pd.DataFrame({"sup.clust": [f"type{t}" for t in cell_type]},
                 index=cells).to_csv(reference)
    return types.SimpleNamespace(tables={"filtered": adata}), reference


@pytest.fixture(scope="module")
def run_folder(tmp_path_factory):
    folder = tmp_path_factory.mktemp("run")
    sdata, reference = _synthetic_run(folder)
    return folder, sdata, reference


def _benchmark(monkeypatch, run_folder, out, fraction, phases=None):
    """Runs the command line of the benchmark; returns the row it wrote."""
    folder, sdata, reference = run_folder
    monkeypatch.setattr(hb, "load_spatialdata", lambda path: sdata)
    monkeypatch.setattr(hb, "ProcessPoolExecutor", ThreadPoolExecutor)
    argv = ["hvg_benchmark.py", "--zarr", "unused.zarr",
            "--nextflow_output", str(folder), "--technology", "CosMx",
            "--dataset_name", "synthetic", "--layer", LAYER,
            "--output_dir", str(out / "work"),
            "--checkpoint_dir", str(out / "published"),
            "--n_bootstrap", "3", "--n_bootstrap_phase3", "3",
            "--n_random_repeats", "2", "--subsample_frac", "0.8",
            "--k_neighbors", "15", "--resolution", "0.5", "--seed", "42",
            "--hvg_fractions", str(fraction),
            "--reference_annotation", str(reference), "--n_jobs", "1"]
    if phases is not None:
        argv += ["--phases", phases]
    monkeypatch.setattr("sys.argv", argv)
    hb.main()
    name = f"{LAYER}_{fraction:.2f}.csv"
    work = out / "work" / "checkpoints" / name
    published = out / "published" / "checkpoints" / name
    row = pd.read_csv(work)
    pd.testing.assert_frame_equal(row, pd.read_csv(published))
    return row


@pytest.fixture(scope="module", params=[0.5, 1.0])
def both_modes(request, run_folder, tmp_path_factory):
    fraction = request.param
    with pytest.MonkeyPatch.context() as mp:
        full = _benchmark(mp, run_folder, tmp_path_factory.mktemp("full"),
                          fraction)
        out4 = tmp_path_factory.mktemp("phase4")
        alone = _benchmark(mp, run_folder, out4, fraction, phases="4")
    return fraction, full, alone, out4


def test_the_default_runs_every_phase_with_the_columns_of_the_benchmark(both_modes):
    fraction, full, _, _ = both_modes
    assert list(full.columns) == COLUMNS[fraction]
    assert len(full) == 1
    assert full.loc[0, "clustering_stability_median_ari"] > 0
    if fraction < 1.0:
        assert full.loc[0, "phase3_protocol"] == hb.PHASE3_PROTOCOL
        assert full.loc[0, "random_stability_values"].startswith("[")


def test_phase4_alone_writes_the_same_row_layout_with_phases_2a_and_3_empty(both_modes):
    fraction, full, alone, _ = both_modes
    assert list(alone.columns) == COLUMNS[fraction]
    assert len(alone) == 1
    skipped = PHASE2A + (PHASE3 if fraction < 1.0 else [])
    assert alone[skipped].isna().all(axis=None)
    assert alone.loc[0, "hvg_fraction"] == fraction
    expected_genes = N_TYPES * N_MARKERS if fraction < 1.0 else 30
    assert alone.loc[0, "n_genes_selected"] == expected_genes
    assert 0.0 < alone.loc[0, "spatial_coherence"] <= 1.0
    assert 0.5 < alone.loc[0, "marker_auroc_mean"] <= 1.0


def test_phase4_alone_gives_the_phase4_values_of_the_full_benchmark(both_modes):
    """Same subsample, clustering and seeds: the values are equal, not close."""
    _, full, alone, _ = both_modes
    shared = BASE_COLUMNS + PHASE4
    pd.testing.assert_frame_equal(alone[shared], full[shared])


def test_phase4_alone_resumes_from_its_own_checkpoint(both_modes, run_folder,
                                                      monkeypatch, capsys):
    fraction, _, alone, out4 = both_modes
    capsys.readouterr()
    again = _benchmark(monkeypatch, run_folder, out4, fraction, phases="4")
    printed = capsys.readouterr().out
    assert "checkpoint exists" in printed
    assert "Phase 4a" not in printed
    pd.testing.assert_frame_equal(again, alone)


def test_phase4_alone_recomputes_a_fraction_left_with_an_error_row(run_folder, monkeypatch,
                                                                  tmp_path):
    folder, _, _ = run_folder
    table = folder / "hvg" / "top_0.5_selected_hvg_per_method.csv"
    hidden = tmp_path / "hidden.csv"
    table.rename(hidden)
    try:
        first = _benchmark(monkeypatch, run_folder, tmp_path, 0.5, phases="4")
    finally:
        hidden.rename(table)
    assert "error" in first.columns and "spatial_coherence" not in first.columns
    again = _benchmark(monkeypatch, run_folder, tmp_path, 0.5, phases="4")
    assert len(again) == 1
    assert 0.0 < again.loc[0, "spatial_coherence"] <= 1.0


def test_the_full_benchmark_recomputes_a_fraction_left_with_an_error_row(run_folder,
                                                                      monkeypatch,
                                                                      tmp_path):
    folder, _, _ = run_folder
    table = folder / "hvg" / "top_1.0_selected_hvg_per_method.csv"
    hidden = tmp_path / "hidden.csv"
    table.rename(hidden)
    try:
        first = _benchmark(monkeypatch, run_folder, tmp_path, 1.0)
    finally:
        hidden.rename(table)
    assert "error" in first.columns and "n_clusters" not in first.columns
    again = _benchmark(monkeypatch, run_folder, tmp_path, 1.0)
    assert list(again.columns) == COLUMNS[1.0]
    assert again.loc[0, "n_clusters"] > 0


NEXTFLOW = Path(__file__).resolve().parents[1] / "run_BISTRO.nf"
GROOVY_ESCAPES = {"\\": "\\", "$": "$", "\n": ""}


def _restore_condition(process):
    """The bash lines of a process of run_BISTRO.nf that decide whether a
    published checkpoint is restored, as the process runs them."""
    text = NEXTFLOW.read_text()
    body = text[text.index(f"process {process} {{"):]
    start = body.index("    CKPT=")
    lines = body[start:body.index("then", start) + len("then")]
    return re.sub(r"\\(\\|\$|\n)", lambda m: GROOVY_ESCAPES[m.group(1)], lines)


@pytest.mark.parametrize("process", ["hvg_benchmark", "goal_metrics"])
def test_only_checkpoints_with_a_phase4_result_are_restored(tmp_path, process):
    condition = _restore_condition(process)
    headers = {
        "good": "dataset,layer,hvg_fraction,n_clusters,spatial_coherence\n",
        "good_crlf": "dataset,layer,hvg_fraction,n_clusters\r\n",
        "error_row": "dataset,layer,hvg_fraction,error\n",
        "no_clusters": "dataset,layer,hvg_fraction,spatial_coherence\n",
        "empty": "",
        "absent": None,
    }
    restored = {}
    for case, header in headers.items():
        published = tmp_path / case
        (published / "checkpoints").mkdir(parents=True)
        if header is not None:
            (published / "checkpoints" / f"{LAYER}_0.75.csv").write_text(header)
        for flag in ("true", "false"):
            script = (condition.replace("${params.restore_published}", flag)
                      .replace("${layerName}", LAYER)
                      + "\n    echo restore\nelse\n    echo compute\nfi\n")
            out = subprocess.run(["bash", "-ue", "-c", f'PUB="{published}"; FRAC=0.75\n'
                                  + script], capture_output=True, text=True, check=True)
            restored[case, flag] = out.stdout.strip() == "restore"
    assert {case for (case, flag), r in restored.items() if r} == {"good", "good_crlf"}
    assert not any(r for (case, flag), r in restored.items() if flag == "false")


def test_the_phases_option_defaults_to_the_full_benchmark():
    parser = hb.build_parser()
    required = ["--zarr", "z", "--nextflow_output", "n", "--technology",
                "CosMx", "--output_dir", "o"]
    assert parser.parse_args(required).phases == "all"
    assert parser.parse_args(required + ["--phases", "4"]).phases == "4"
    with pytest.raises(SystemExit):
        parser.parse_args(required + ["--phases", "3"])
