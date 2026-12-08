# Outputs

Short names: HVG, highly variable gene; FOV, field of view; OLS, ordinary
least squares; MELM, mixed-effects linear model; LRT, likelihood-ratio test;
BIC, Bayesian information criterion; ARI, adjusted Rand index; NMI,
normalized mutual information; AUROC, area under the receiver operating
characteristic curve; REML, restricted maximum likelihood; τ², the variance
of the FOV random intercepts of the mixed-effects model; TMM, trimmed mean of
M-values; CPM, CP10K and CP100, counts scaled to one million, 10,000 and 100
per cell; logpac, the log percentile-adjusted counts of SpaNorm; N, the number
of cells modelled.

All outputs are written to `params.output_folder_path`, in the sub-folders
named in the config:

```
<output_folder_path>/
├── BISTRO_report.html                   # decision layer: all diagnostics for this dataset in one self-contained report
├── decision_summary.csv                 # decision layer: the decision summary as a table
├── stages_computed.json                 # decision layer: which stage ran and which the configuration skipped
├── color_palette.csv                    # the colour (a line of color_list) given to each cell type
├── norm/                                # one CSV per normalization (cells × genes)
│   ├── *_counts.csv, *_metadata.csv     # raw matrix and FOV-enriched metadata
│   ├── *_areaNorm.csv, *_cpm.csv, …     # the 11 normalization layers
│   └── *_areaSF.csv, *_cpmSF.csv, …     # size factors (where applicable)
├── hvg/                                 # per-layer HVG tables and top-fraction selections
├── annotation/                          # InSituType cell-type calls per HVG fraction, with the inputs of each call
├── pathway/                             # per HVG fraction, the share of each MSigDB (Molecular Signatures Database) Hallmark
│                                        #   gene set (*_HVG_Hallmarks.csv) and 3CA (Curated Cancer Cell Atlas) metaprogram
│                                        #   (*_HVG_CellAtlas.csv) retained by the HVGs of each normalization
├── plots/                               # UpSet plots of the HVG selections; pathway plots in plots/pathway/
└── evaluation/
    ├── batch_effect/                    # per-layer summary (class, status, OLS and MELM), random intercepts, FOV summary;
    │                                    #   *_cell_overview.csv: cell_ID, x, y, tissue, FOV and library size of at most
    │                                    #   50,000 cells, the positions of the maps of the report
    │   ├── *_fov_signals.csv            # only with fovSignals.enabled = true under -profile full:
    │   ├── *_signal_drift_summary.csv   #   per-FOV signal table, one row per signal (FOV effect, drift,
    │   └── *_signal_intercepts.csv      #   correlation with library size), per-FOV series of each signal
    ├── transformation/                  # mean-variance, PC1 (first principal component) correlation, transform summary;
    │                                    #   slope, Spearman, LOWESS (locally weighted scatterplot smoothing) and binned CV
    │                                    #   (coefficient of variation) use the genes with a positive mean and a positive
    │                                    #   variance under the combination
    ├── hvg_benchmark/                   # per layer and fraction: clustering stability, coherence, AUROC
    ├── goal_metrics/                    # only with skip_hvg_bench = true and skip_goal_metrics = false:
    │                                    #   spatial coherence and marker AUROC per layer at the HVG threshold
    ├── annotation_agreement/            # pairwise ARI between normalizations
    └── niche/                           # per layer and setting: niche labels, enrichment and count tables;
                                         #   per layer: summary, stability, seed replicates, FOV table, timing;
                                         #   pairwise ARI between layers per setting, mean ARI, cell regions
```

## The batch-effect summary

`evaluation/batch_effect/<datasetName>_batch_effect_summary.csv` has one row
per normalization layer. Before any model is fitted, each layer is assigned a
class from its per-cell row sums (`response_class`), and `fit_status` says
what happened to it:

| `response_class` | Layers | What is modelled | What is reported |
|---|---|---|---|
| `library_size` | raw counts, areaNorm, DESeq2, TMM, SpaNorm-logpac; scran while its size factors are computed (up to 50,000 cells) | log(1 + row sum) | τ² with its bootstrap interval, the FOV variance share (`icc_reml`), LRT, ΔBIC, drift of the FOV random intercepts on the FOV index, end-to-end bias shift (`bias_shift_pct`) |
| `pearson_residual` | scTransform, SpaNorm-pearson | per-cell mean residual, every residual bounded at ±√(N/30) | LRT, ΔBIC, the FOV variance share with its interval, drift correlation; no relative bias and no bias shift |
| `constant_sum` | CP100, CP10K, CPM; scran above 50,000 cells | nothing: every cell has the same total, so the FOV models are not defined | `fit_status = not_applicable_constant_library_size`, every statistic empty |

`fit_status` is `fitted`, `fitted_not_converged`,
`not_applicable_constant_library_size` or `failed: <ErrorType>: <message>`; a
layer that fails keeps its row. The report and the band column of
`decision_summary.csv` print the constant-sum status as "no variability between
FOVs (constant library size)". The LRT of the FOV variance is referenced to the
boundary mixture ½χ²₀ + ½χ²₁ (`lrt_reference`; p = 1 when the statistic is
zero), ΔBIC counts the residual variance in both models (ΔBIC = LRT statistic −
log N), and the intervals come from a cluster bootstrap that resamples FOVs
(`n_boot_ci` draws; 0 skips it). The model pickle is light by default
(parameter tables, variance components, log-likelihoods, intercepts and
bootstrap draws); `--save_models full` of `bin/evaluation/batch_effect.py`
keeps the statsmodels objects, and `--diagnostic_fov_ols` adds the linear
model with one dummy per FOV (`aic_with_fov`, `bic_with_fov`), whose design
matrix is large.

The report and the decision summary are written for every configuration,
including runs with `skip_annotation = true`, `skip_hvg_bench = true` or
`skip_batch_effect = true`. A section whose stage the run skipped is marked
as not computed, with the reason, and no file of that stage is read, even
when an earlier configuration left some in the run folder.
`stages_computed.json` records the configuration the workflow resolved (skip
flags, normalization layers, HVG and annotation fractions) and the status of
every stage, of every report section except the glossary (`report_sections`,
keyed by the section title) and of every decision block.

## The decision summary

The report opens with a table of contents and the decision summary, the
output of the decision layer: the recommendation bands of Supplementary Table 1
of the manuscript applied to the diagnostics of this dataset, each positioned
against the same quantity on the benchmark slides. The summary starts with a
table of the run settings and of the stages, computed or not, and gives one
short finding per block, with its recommendation in a blue box and each
caution in a yellow box, which the section of the block repeats next to its
figures. Input checks that fail also appear, in a yellow box, at the top of
the summary. It has seven blocks: FOV drift, with its band and
recommended action; residual FOV effect by normalization; variance
stabilization; normalization by analytical goal; HVG threshold; a caveat on
annotation agreement; and the spatial niches, ranked per normalization by each
niche diagnostic at one setting of the grid, without an action band. The
figures and details of each block are in the section of its topic, after the
dataset overview (a table of the dataset, platform, numbers of cells and FOVs,
with how many of them the FOV model keeps, tissue categories and the reference
profile of the cell-type annotation, then the spatial overview and the
pipeline diagnostics): FOV batch effect (blocks 1
and 2, with the mixed-effects model fitted to each layer written as a formula,
the mean library size per FOV and the drift along the FOV order), variance
stabilization (block 3), HVG selection (block 5), normalization by analysis
goal (block 4), cell typing (maps and composition of the cell types of each
layer, then the agreement between layers, block 6) and spatial niches (block 7,
with the niche maps of each layer at the default setting of the grid). The
spatial coherence and marker AUROC of block 4 come from the HVG benchmark or,
when the benchmark is skipped and `skip_goal_metrics = false`, from
`evaluation/goal_metrics/`. A block
whose inputs the run did not write (for example the HVG benchmark under
`skip_hvg_bench = true`) is reported as not computed, with the reason, and
that status agrees with `stages_computed.json`. Block 1 also lists the per-FOV
quality-control signals when the run computed them (the full configuration
with `fovSignals.enabled = true`: drift r, adjusted p and the correlation of
their FOV effect with that of library size), as descriptive evidence without a
band, since the benchmark reference carries no distribution for them.

`decision_summary.csv` holds the values behind the blocks, one row per
quantity, with the columns `block`,
`quantity`, `dataset_value`, `benchmark_median`, `benchmark_min`,
`benchmark_max`, `percentile_rank`, `band`, `evidence_class`,
`recommendation` and `reference_version`.

The benchmark values come from `reference/benchmark_reference_<date>.csv`,
built by
[BISTRO-benchmark](https://github.com/digitalpathologybern/BISTRO-benchmark)
from the benchmark runs and shipped here with a sidecar `.json` that records
the pipeline commits, the cohort and the status of the table. The current
table, `reference/benchmark_reference_2026-12-01.csv`, holds the 21 benchmark
slides of the 2026-11-11 cohort; its spatial niche rows (block 7) cover all 21
slides, and the rows computed against region annotations (the enrichment of
the niches within the regions and the NMI between niche and FOV within
regions) cover the seven Xenium slides with pathologist regions. The dataset
under analysis is left out of its own benchmark values when it is one of the
benchmark slides. `params.benchmarkReference` selects another table. The
constants of Supplementary Table 1 are in `bin/report/decision_bands.json`.

Each row states what its diagnostic measures (column `evidence_class`):

- `statistical`: a property of the data representation itself, before any
  clustering or annotation (FOV drift, residual FOV effect, variance
  stabilization);
- `internal`: the internal consistency of a pipeline or the agreement between
  pipelines, measured without any independent observation of the tissue
  (normalization by goal, HVG threshold, annotation agreement, and the
  continuity, agreement and FOV rows of the spatial niches);
- `external`: agreement with an independent observation of the same tissue
  supplied by the user (the enrichment rows of the spatial niches), computed
  only where the user supplies region annotations that are not themselves
  computational (block 7). No other block computes it.
