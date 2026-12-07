# Inputs, parameters and running

The short path from a new dataset to a report is in the
[README](../README.md#instructions-for-use-a-new-dataset). This page is the
reference behind it.

Short names: HVG, highly variable gene; FOV, field of view; QC, quality
control; scRNA-seq, single-cell RNA sequencing; H&E, hematoxylin and eosin;
TMA, tissue microarray; ARI, adjusted Rand index; NMI, normalized mutual
information; AUROC, area under the receiver operating characteristic curve;
CHAOS, the spatial continuity score of a partition; τ², the variance of the
FOV random intercepts of the mixed-effects model; TMM (also `tmm`), trimmed
mean of M-values; `cpm`, `cp10k` and `cp100`, counts scaled to one million,
10,000 and 100 per cell; logpac, the log percentile-adjusted counts of
SpaNorm; NA, a missing value in R; BANKSY, the spatial clustering method of
the niche step.

**Contents:** [Inputs](#inputs) · [Parameters](#parameters) ·
[Profiles](#profiles) · [FOV assignment](#fov-assignment) ·
[FOV order file](#fov-order-file) ·
[Per-FOV quality-control signals](#per-fov-quality-control-signals) ·
[Spatial niches](#spatial-niches) · [Goal metrics](#goal-metrics) ·
[Negative controls and the InSituType background](#negative-controls-and-the-insitutype-background) ·
[Reference annotation for the HVG benchmark](#reference-annotation-for-the-hvg-benchmark) ·
[Running on a cluster](#running-on-a-cluster) ·
[Launcher script](#launcher-script) · [Resuming](#resuming) ·
[Scripts of `bin/`](#scripts-of-bin)

All spatial coordinates are in micrometers (µm) throughout the pipeline.

## Inputs

BISTRO starts from data that has already been quality-controlled: it does no
cell or gene filtering of its own, so whatever is in `tables['filtered']` is
what gets evaluated. Producing that archive from a vendor export is out of
scope for this repository.

| File | Required | Purpose |
|---|---|---|
| `filtered.zarr` | yes | QC'd expression and cell metadata (schema below) |
| scRNA-seq reference | if `skip_annotation = false` | InSituType cell-type calling |
| tissue annotation | yes | fixed effect of the batch-effect model |
| H&E alignment matrix | optional, for a GeoJSON annotation drawn on a separate H&E image | maps H&E pixels to image pixels |

[`examples/demo-dataset/make_demo_dataset.py`](../examples/demo-dataset/make_demo_dataset.py)
is a working implementation of everything below. Where this page and that
script disagree, the script is correct.

### `filtered.zarr`

A [SpatialData](https://spatialdata.scverse.org) zarr archive. Only the table
is read; images, shapes and points are ignored (shape centroids are consulted
only as a last-resort fallback for coordinates).

| Element | Required | Notes |
|---|---|---|
| `tables['filtered']` | **yes** | the AnnData that the whole pipeline operates on |
| `tables['table']` | no | the raw table, before filtering. If present, it is re-indexed alongside `filtered` for MERSCOPE `EntityID` data, and its control features give the annotation the number of negative-control features of the panel (see [Negative controls](#negative-controls-and-the-insitutype-background)) |

**`X`, the expression matrix**

- Raw integer counts, cells × genes, dense or `scipy.sparse`.
- Not normalized or log-transformed: every method starts from these counts,
  and TMM, scran and DESeq2 estimate size factors that are only meaningful on
  raw counts.
- Negative-control probes removed from `X`; their per-cell total is carried in
  `obs` (`total_counts_Negative`).

**`var`, the genes**

- `var_names` holds unique gene symbols that overlap the row names of the
  scRNA-seq reference; without overlap the annotation has no usable genes and
  the run stops.
- InSituType needs at least 10 genes shared between a call and the reference.
  A normalization whose HVG list at a given fraction shares fewer (for example
  30 HVGs of a 300-gene panel at the 10% fraction) is skipped with a warning
  and writes no annotation file; the other normalizations and fractions
  proceed.
- The R stages turn `-`, `_`, `:`, `/` and spaces into `.`
  (`clean_gene_names()` in `bin/annotation/run_insitutype.R`, and the same
  substitutions in `bin/plotters/hvg_upset_plot.py`). Symbols free of those
  characters are safest.

**The `obs` index.** Cell IDs, unique and stable: they join the expression
matrix, the metadata, the tissue annotation and every annotation output, so
they must survive a CSV round trip unchanged. An `EntityID` column (the
MERSCOPE convention) is promoted to the index automatically.

**Required `obs` columns**, in micrometers:

| Column | Type | Used by |
|---|---|---|
| `x_local_um`, `y_local_um` | float | pseudo-FOV rasterization; SpaNorm coordinates on Xenium and MERSCOPE |
| `x_global_um`, `y_global_um` | float | SpaNorm coordinates on CosMx; GeoJSON point-in-polygon; spatial plots; spatial niches |
| `area_um2` | float | `areaNorm` size factors (required unless `params.normalizations` leaves `areaNorm` out) |

**Conditionally required `obs` columns:**

| Column | When | Notes |
|---|---|---|
| `total_counts_Negative` | `skip_annotation = false` | **sum** of the negative-control counts per cell; divided by `negative_features` to give the per-cell mean InSituType expects |
| `fov` | platforms with native FOVs (CosMx) | integer FOV index; if absent or constant, `assignFOV` rasterizes pseudo-FOVs from `x_local_um` and `y_local_um` with the tile size of the technology |
| `fov_center_x_um`, `fov_center_y_um` | never supplied by hand | computed by `assignFOV` when missing |

Other columns are carried through to the metadata CSV untouched.

**FOV numbering is the acquisition order.** The drift analysis regresses the
per-FOV random intercepts on the FOV index, so on platforms with native FOVs
`fov` should increase in the order the instrument imaged the tiles.
Rasterized platforms get a row-primary `fov` and a column-primary `fov_perp`,
so that the two scan directions can be compared. Where a drift is detected,
keep the FOV identity as a covariate in downstream models.

### scRNA-seq reference

| Extension | Expected contents |
|---|---|
| `.RData` | an object named exactly **`profile_matrix`**, genes × cell types, mean expression on the linear scale |
| `.rds` | a Seurat object with a `CellType` column; profiles are built with `AggregateExpression` as counts per 10,000 of the summed counts of each cell type |

InSituType needs **linear-scale** profiles (mean counts, mean counts per
10,000, background-subtracted mean counts): only the shape of a profile across
the genes matters, and a log transform compresses it. `run_insitutype.R`
checks the reference before annotating. It stops when the profiles hold NA,
infinite or negative values, and when they look log-transformed: across cell
types, a median skewness of the nonzero values below 12 together with a median
ratio of the maximum to the 99th percentile below 8. With fewer than 8,000
expressed genes these statistics are not reliable, so a log-looking reference
gives a warning instead of stopping the run.

### Tissue annotation

Required: the fixed effect of the batch-effect model is
`log_LS ~ C(tissue_annotations)`.

| Format | Requirements |
|---|---|
| `.csv` | a `tissue_annotations` column (`niche` and `banksy_0.8` are accepted and renamed), keyed by a `cell_ID` column or by the unnamed index column, matching the `obs` index |
| `.geojson` | a QuPath export whose `classification.name` gives the region label; assigned by point-in-polygon against `x_global_um` and `y_global_um` |

The same annotation anchors the spatial niche step: the enrichment of the
niches within the regions and the NMI between niche and FOV within regions are
computed against it. When the region labels are themselves computational
(clusters of the expression data, or labels computed by the vendor), set
`regions_are_computational = true`: the two diagnostics are then not computed,
since agreement with such labels is not agreement with an independent
observation of the tissue.

### H&E alignment matrix

Optional, and used only with a GeoJSON annotation whose polygons were drawn
on a separate H&E image: a 3 × 3 affine matrix as a headerless CSV, applied to
the polygons before they are scaled from image pixels to micrometers by
`pixelSize`. Without it, the polygons are scaled by `pixelSize` alone.

## Parameters

A dataset is described by one `.config` file.
[`examples/new_dataset.config`](../examples/new_dataset.config) holds the
parameters that have no default; the
[configurations of the manuscript runs](../sample_configs/) show every
parameter in use. A configuration copied from there carries settings of its
own slide that a new dataset removes or repoints: `fovMap` (five Xenium
configurations), `fovTileUm` (two Xenium configurations), `fovOrderPath` (two
CosMx configurations) and `regions_are_computational = true` (eight
configurations whose region labels are computational). All parameters, with
their defaults where the workflow sets one:

```groovy
params {
    // ── Input data ──────────────────────────────────────────────────────
    zarrFile          = '/path/to/dataset_filtered.zarr'
    scReferenceFile   = '/path/to/scRNAseq_reference.RData'
    tissueAnnotation  = '/path/to/annotations.geojson'    // or .csv
    heAlignmentPath   = '/path/to/he_imagealignment.csv'  // optional, for a .geojson drawn on a separate H&E image, or ''
    fovOrderPath      = ''                                // optional CSV (columns fov, order), see "FOV order file"
    pixelSize         = 0.2125                            // µm per image pixel

    // ── Dataset metadata ────────────────────────────────────────────────
    datasetName  = 'MyDataset'
    technology   = 'Xenium'        // 'CosMx' | 'Xenium' | 'MERSCOPE'

    // ── Negative controls (annotation) ──────────────────────────────────
    // Negative-control features of the panel (probes or blank barcodes)
    // summed into total_counts_Negative. Optional when the store keeps its
    // raw table, which is then counted; the two must agree.
    negative_features = 20
    // allow_no_background = true  // only for a dataset without negative-control counts

    // ── SpaNorm ─────────────────────────────────────────────────────────
    separate_fovs = '1'            // SpaNorm per FOV ('1') or global ('0')

    // ── FOV assignment (optional, see "FOV assignment") ─────────────────
    // fovMap    = '/path/to/fov_map.csv'  // per-cell FOV map, takes precedence over a fov
    //                                     // column of obs and over rasterization
    // fovTileUm = '600,720'               // width,height in µm of the rasterized pseudo-FOVs,
    //                                     // instead of the default of the technology

    // ── Batch-effect model (optional) ───────────────────────────────────
    // vc_column           = 'patient'     // obs column the FOVs are nested in (the cores
    //                                     // of a tissue microarray within patients)
    // fixed_effect_column = 'location'    // obs column used as the fixed effect instead of
    //                                     // the tissue annotation

    // ── Normalization layers ────────────────────────────────────────────
    // Space-separated; 'none' is mandatory; a name that is not implemented
    // is reported with a warning and skipped. Default: all eleven.
    // normalizations = 'none cpm cp10k cp100 tmm scran deseq2 areaNorm scTransform spanorm-logpac spanorm-pearson'

    // ── Output ──────────────────────────────────────────────────────────
    output_folder_path = '/path/to/output/MyDataset/'
    outputNorm = 'norm'; outputHVG = 'hvg'; outputAnno = 'annotation'
    outputEval = 'evaluation'; outputPlots = 'plots'; outputPathway = 'pathway'
    outputTrans = 'trans'; outputDims = 'dims'; temporary = 'tmp'

    // ── Colours of the cell types ───────────────────────────────────────
    // No default; needed whenever the annotation runs. A text file without
    // header, one colour per line, with more lines than cell types.
    color_list = '/path/to/color_list.txt'

    // ── HVG benchmark ───────────────────────────────────────────────────
    hvg_fractions        = '0.1 0.25 0.5 0.75 1.0'
    hvg_n_bootstrap      = 100
    hvg_subsample_frac   = 0.80
    hvg_n_random_repeats = 5
    hvg_k_neighbors      = 15
    hvg_resolution       = 0.5
    hvg_seed             = 42
    hvgThreshold         = '0.75'

    // ── Annotation fractions ────────────────────────────────────────────
    // HVG fractions at which InSituType annotation and the pathway analysis
    // run: a subset of hvg_fractions containing hvgThreshold, or 'threshold'
    // (hvgThreshold only, the default) or 'all' (every fraction of
    // hvg_fractions). 1.0 is added automatically when the HVG benchmark or
    // the goal metrics run without a referenceAnnotation. The profiles set
    // it; a value here overrides them, so leave it commented when you use them.
    // annotation_fractions = 'threshold'

    n_boot_ci            = 200     // bootstrap draws for the intervals of τ² and of the
                                   // FOV variance share (0 = preview, no intervals)

    // ── Per-FOV quality-control signal diagnostic ────────────────────────
    // Off by default, and honoured under -profile full only. A config sets
    // the keys it changes; the values below are the defaults.
    fovSignals {
        enabled                  = false
        negativeColumn           = 'total_counts_Negative'
        systemColumn             = 'total_counts_System'
        areaColumn               = 'area_um2'
        intensityColumns         = []   // no default: name the per-cell intensity columns of your obs
        transcriptFile           = ''   // optional: a transcript table (CSV or Parquet, one row per
                                        // transcript) for the assignment fraction
        transcriptFovColumn      = ''   // its FOV column
        transcriptCellColumn     = ''   // its cell column
        unassignedFractionColumn = ''   // optional alternative: a per-FOV unassigned-transcript
                                        // fraction in obs, used when transcriptFile is empty
    }

    // ── Spatial niche identification (BANKSY) ────────────────────────────
    // skip_niche = false          // set by the profiles (diagnose: true,
                                   // full: false); a value here overrides them
    niche_lambdas             = '0.2,0.8'       // BANKSY mixing parameters
    niche_resolutions         = '0.5,0.8,1.0'   // Leiden resolutions
    niche_nonspatial_baseline = true            // also lambda 0, the own expression alone
    niche_seed_replicates     = 1               // further Leiden seeds per setting
    niche_k_geom              = 15              // spatial neighbours
    niche_n_pcs               = 20              // principal components of the BANKSY matrix
    niche_max_m               = 1               // highest order of the azimuthal Gabor filter
    niche_seed                = 1234
    regions_are_computational = false           // true: the tissue annotation is computational,
                                                // no enrichment against it

    // ── Reference annotation (marker-gene AUROC of the HVG benchmark) ────
    // Optional. Leave empty to use the pipeline's own InSituType output for
    // the `none` normalization at 100% HVG. Must be set to an existing
    // annotation CSV when skip_annotation = true and skip_hvg_bench = false,
    // or skip_goal_metrics = false.
    referenceAnnotation = ''

    // ── Benchmark values of the decision summary ────────────────────────
    // benchmarkReference = ''     // empty: the newest table in reference/

    // ── Toggles ─────────────────────────────────────────────────────────
    skip_annotation = false
    skip_pathway    = false
    // skip_hvg_bench = false      // set by the profiles (diagnose: true,
                                   // full: false); a value here overrides them
    // skip_goal_metrics = true    // false: the goal metrics without the HVG
                                   // benchmark (see "Goal metrics")
    skip_batch_effect = false      // true leaves the batch-effect evaluation
                                   // out of the run
    restore_published = true       // restore a step whose outputs already exist
}
```

`hvg_fractions` drives the HVG selection (one table per layer and fraction)
and the UpSet plot; `annotation_fractions` says at which of those fractions
the cell-type annotation and the pathway analysis run. By default that is the
configured HVG threshold alone (`hvgThreshold`, 0.75 by default), which is the
only fraction the annotation agreement reads.

## Profiles

[`nextflow.config`](../nextflow.config) defines two profiles, selected with
`-profile`:

| Profile | HVG benchmark | Spatial niches | Goal metrics | Annotation and pathway analysis | Use |
|---|---|---|---|---|---|
| `diagnose` | skipped (`skip_hvg_bench = true`) | skipped (`skip_niche = true`) | skipped (`skip_goal_metrics = true`) | at the configured HVG threshold only (`annotation_fractions = 'threshold'`) | the lightweight diagnostic configuration, the recommended entry point for a new dataset |
| `full` | run (`skip_hvg_bench = false`) | run (`skip_niche = false`) | computed by the HVG benchmark | at every fraction of `hvg_fractions` (`annotation_fractions = 'all'`) | the configuration of the 21 benchmark runs of the manuscript |

Both run every layer of `normalizations`, the batch-effect evaluation, the
transformation analysis, the HVG selection at every fraction of
`hvg_fractions`, the annotation agreement and the report with its decision
summary. The per-FOV quality-control signal diagnostic runs under `full` only,
when the dataset config sets `fovSignals.enabled = true`.

**Switching steps on under `diagnose`.** The spatial niches
(`skip_niche = false`) and the goal metrics (`skip_goal_metrics = false`, see
[Goal metrics](#goal-metrics)) can be added to `diagnose` without the HVG
benchmark, on the command line

```bash
nextflow run run_BISTRO.nf -c my_dataset.config -profile diagnose --skip_niche false --skip_goal_metrics false
```

or with the same two settings in the `params` block of the dataset config,
where [`examples/new_dataset.config`](../examples/new_dataset.config) holds
them as commented lines.

Nextflow tasks of one run, with eleven normalization layers and five HVG
fractions:

| Step (process) | `full` | `diagnose` |
|---|---|---|
| Read the store, assign FOVs (`readZarr`, `assignFOV`) | 2 | 2 |
| Normalization, one task per layer | 11 | 11 |
| HVG selection, one task per layer (`hvg_selection`), and the UpSet plot (`hvg_upset_plot`) | 11 + 1 | 11 + 1 |
| Spatial niches, one task per layer (`niche_identification`), and the pairwise ARI (`niche_pairwise_ari`) | 11 + 1 | 0 |
| Pathway analysis, one task per annotation fraction (`pathway_analysis_hvg`) | 5 | 1 |
| Annotation: control features (`control_features`), InSituType per annotation fraction (`insitutype_annotation`), colour map (`cell_type_to_colormap`) | 1 + 5 + 1 | 1 + 1 + 1 |
| Batch-effect evaluation (`batch_effect_evaluation`) | 1 | 1 |
| Transformation analysis (`transformation_analysis`) | 1 | 1 |
| HVG benchmark, one task per layer and HVG fraction (`hvg_benchmark`) | 55 | 0 |
| Goal metrics, one task per layer (`goal_metrics`) | 0 | 0 |
| Annotation agreement (`annotation_agreement`) | 1 | 1 |
| Report (`generate_report`) | 1 | 1 |
| **Total** | **108** | **33** |

Under `diagnose`, `skip_goal_metrics = false` adds the 11 goal metric tasks
and, without a `referenceAnnotation`, an annotation task and a pathway task
at 1.0 (46 tasks in all); `skip_niche = false` adds the 12 tasks of the niche
step (45). The demo, with two HVG fractions and without the pathway step, has
67 tasks under `full`.

**Without `-profile`** the defaults of the workflow apply: the HVG benchmark
and the niche step run, the per-FOV signal diagnostic does not, and the
annotation runs at `hvgThreshold` and, because the benchmark takes it as its
reference labels, at `1.0`. That is neither configuration.

**Precedence.** A profile is applied when `nextflow.config` is read, before
the `-c` files, so a dataset config that sets `skip_hvg_bench`, `skip_niche`,
`skip_goal_metrics` or `annotation_fractions` overrides the profile, and a
value on the command line (`--skip_niche false`) overrides both. The 21
benchmark configurations of `sample_configs/` set none of the four, so the
profile decides; the in-house configuration, `TMA_1404.config`, sets
`skip_hvg_bench = true` and `skip_niche = true`. `annotation_fractions` takes
the values `threshold` and `all` for the same reason: the profile cannot read
the `hvgThreshold` or `hvg_fractions` of a config applied after it, so
`run_BISTRO.nf` resolves them. `stages_computed.json` records which stages
ran (see [Outputs](output.md)).

## FOV assignment

The process `assignFOV` gives every cell its FOV, from the first of three
sources that applies:

1. `fovMap`, a per-cell FOV map: a CSV with the columns `cell_id`, `fov` and,
   optionally, `fov_perp` and `fov_name`. It is meant for Xenium, which
   records the tile of each transcript (`fov_name`, analysis software 1.4
   onward) and no tile in the cell table.
   `bin/preprocessing/make_fov_map.py` builds the map from the transcript
   table of the vendor: each cell gets the tile that holds most of its
   transcripts, and the tiles are numbered row by row over their labels
   (`fov`) and column by column (`fov_perp`):

   ```bash
   python bin/preprocessing/make_fov_map.py --transcripts transcripts.parquet --output fov_map
   ```

2. a `fov` column of `obs` with more than one value, the native FOVs of a
   platform that reports them per cell;
3. otherwise, pseudo-FOVs rasterized from `x_local_um` and `y_local_um` on a
   grid with the tile size of the technology (600 × 720 µm for Xenium,
   223 × 223 µm for MERSCOPE), numbered row by row (`fov`) and column by
   column (`fov_perp`). `fovTileUm = 'width,height'` sets another tile size.

Among the sample configurations, five Xenium ones set `fovMap` and two set
`fovTileUm`.

## FOV order file

`fovOrderPath` names an optional CSV with the columns `fov` and `order`, one
row per FOV. The FOV index of the drift test and of the batch-effect tables is
then the rank of each FOV in that order instead of the rank of its
identifier, and the intercepts table carries it in the column `fov_index`.
Every FOV of the run must be listed, and no two FOVs may share an order.

Two sample configurations use such a file, `cosmx-normalPancreas-18k.config`
and `cosmx-normalPrefrontalCortex.config`. Their tables are in
[`sample_configs/fov_order/`](../sample_configs/fov_order/), named after their
configuration; each holds the FOV identifiers of the slide and the order that
the data release of the slide gives them. The two configurations reach them
through `projectDir`, the folder that holds `run_BISTRO.nf`, so the path
resolves wherever the repository is cloned.

## Per-FOV quality-control signals

With `fovSignals.enabled = true` under `-profile full`, the batch-effect
evaluation also tests the quality-control signals of the run for a FOV effect.
Each per-cell signal (the negative-probe count, the system-probe count, every
column of `intensityColumns`, the cell area) is fitted with the mixed model of
the batch-effect evaluation, with log(1 + value) as the response (log(value)
for the area), the tissue annotation as the fixed effect and the FOV as the
random intercept. The two per-FOV signals, the cell density (the number of
cells of the FOV) and the transcript assignment fraction, are regressed on the
FOV index with the tissue composition of the FOV as covariates; they need at
least K + 3 FOVs for K tissue levels. For every signal the diagnostic reports
the drift of its per-FOV effect on the FOV index, with a Benjamini-Hochberg
adjusted p-value across the signals of the run, and the correlation across
FOVs of that effect with the FOV effect of library size on raw counts
(`evaluation/batch_effect/<datasetName>_signal_drift_summary.csv`).

A signal that is enabled but has no column and no default is skipped with a
warning that names it and the key to set; so is a signal whose column is not
in `obs`. The run does not fail. Enabled under a profile other than `full`,
the diagnostic is skipped with a warning that names the key and the profile.

The assignment fraction is read from a transcript table (`transcriptFile`
with `transcriptFovColumn` and `transcriptCellColumn`: the rows of the FOV
with a cell identifier over the rows of the FOV; an empty value, 0, -1 or
`UNASSIGNED` marks an unassigned transcript, and every row of the table
counts, so filter the table to the transcripts that should count beforehand)
or, without a table, from `unassignedFractionColumn`. When `obs` holds a
column named like `transcriptFovColumn`, its values are mapped to the FOV
identifiers of the run. BISTRO does not compute per-cell intensities from
images: compute them once and name the column in `intensityColumns`.

## Spatial niches

The step runs under `full`, and under `diagnose` with `skip_niche = false`.
After the HVG selection, each normalization layer is clustered into cellular
niches with BANKSY on the genes it selects at `hvgThreshold`: the BANKSY
matrix of each mixing parameter of `niche_lambdas` (the own expression, the
neighbour mean and the azimuthal Gabor filter term over `niche_k_geom`
spatial neighbours) is reduced to `niche_n_pcs` principal components and
clustered with Leiden at each resolution of `niche_resolutions`. Four
diagnostics are written per partition: the enrichment of the niches within
the tissue regions (summarized by the NMI between niche and region and by the
mean over regions of the largest log2 enrichment), the spatial continuity
(CHAOS), the pairwise ARI between the layers at the same setting, and the NMI
between niche and FOV within regions that span at least two FOVs. The step
needs `x_global_um` and `y_global_um` in the metadata and the pybanksy
package.

Its resources are requested in `run_BISTRO.nf` (4 CPUs, 64 GB and 6 hours per
layer). A generic `cpus`, `memory` or `time` setting of a config does not
replace them; a `withName: 'niche_identification'` selector in the `process`
block does. Eleven sample configurations request 8 CPUs per layer this way
(see [the runs of the manuscript](manuscript.md#the-22-configurations)).

## Goal metrics

The report section "Normalization by analysis goal" reads two metrics per
normalization layer: the spatial coherence of its Leiden clusters (phase 4a
of `bin/evaluation/hvg_benchmark.py`: the share of the `hvg_k_neighbors`
spatial nearest neighbours of a cell that fall in its cluster, averaged over
the cells) and the marker AUROC (phase 4b: the mean one-versus-rest AUROC of
the five top marker genes of each reference cell type). The HVG benchmark
computes them at every HVG fraction. Without the benchmark,
`skip_goal_metrics = false` computes them alone: the process `goal_metrics`
runs phase 4 (`hvg_benchmark.py --phases 4`) once per layer at
`hvgThreshold`, on the subsample, clustering and seeds of the benchmark
(`hvg_subsample_frac`, `hvg_k_neighbors`, `hvg_resolution`, `hvg_seed`), so
its values equal those of the benchmark at that fraction. It writes
`evaluation/goal_metrics/checkpoints/<layer>_<fraction>.csv`, rows of the
benchmark layout whose columns of phases 2a and 3 are empty. When the
benchmark runs, the step does not.

The reference labels of the marker AUROC are those of the benchmark
([Reference annotation](#reference-annotation-for-the-hvg-benchmark)):
`referenceAnnotation` when it is set, otherwise the annotation of the `none`
layer at 1.0, which is then added to the annotation fractions (one more
annotation task and pathway task; `hvg_fractions` must include 1.0).

The tasks take the generic resources of the config, as `hvg_benchmark` does: a
`withName: 'hvg_benchmark'` selector does not reach them,
`withName: 'goal_metrics'` (or `'hvg_benchmark|goal_metrics'`) does.

## Negative controls and the InSituType background

InSituType takes, for each cell, its **mean** negative-control count. BISTRO
computes it as `total_counts_Negative` divided by the number of
negative-control features of the panel (negative probes, or blank barcodes on
MERSCOPE): for example 10 on the CosMx 1,000-plex panel, 20 on the CosMx
6,000-plex and the Xenium 280- to 325-plex panels, 40 on the Xenium
5,000-plex panel and 50 on the CosMx whole-transcriptome and MERSCOPE
500-plex panels. InSituType does not use this mean as the background of the
cell itself: it fits one slope through the origin of the means on the mean
count of each cell over the genes used and adds the fitted value to every
gene, so a wrong number rescales the background of every cell by the same
factor.

- `negative_features` gives the number. When it is unset, BISTRO counts the
  negative-control features of the raw table of the store
  (`tables['table']`): those flagged in the boolean `var` column `Negative`,
  or, without that column, those named `NegPrb*`, `Negative*`,
  `NegControlProbe*` or `Blank*`. When the config and the store both give a
  number they must agree, or the annotation stops.
- A dataset without negative-control counts (no `total_counts_Negative`
  column, or zero in every cell), or whose number of negative-control
  features is unknown, stops the annotation. Set `allow_no_background = true`
  to annotate it without a background term: InSituType then uses its floor
  (1e-5 per gene) for every cell.
- Each annotation task writes `annotation/<fraction>_HVG_insitutype_inputs.tsv`,
  one row per normalization: the genes used, the number of negative-control
  features and where it came from, the background mode and slope, and the
  reference with its scale statistics. `annotation/control_features.tsv`
  lists the control features found in the store.

The annotation uses no random numbers: the same inputs give the same labels.

## Reference annotation for the HVG benchmark

The marker-gene AUROC of the HVG benchmark and of the goal metrics (phase 4b
of `bin/evaluation/hvg_benchmark.py`) scores each normalization against a
fixed set of cell-type labels: by default the InSituType calls for the `none`
normalization at 100% HVG (`annotation/1.0_HVG_none_annotation.csv`), which
the pipeline produces itself. That file exists only when the annotation runs,
so `skip_annotation = true` with `skip_hvg_bench = false`, or with
`skip_goal_metrics = false`, requires an explicit reference:

```groovy
referenceAnnotation = '/path/to/1.0_HVG_none_annotation.csv'
```

The file holds cell IDs in the index column and labels in a `sup.clust`
column (a single-column CSV also works). Set while the annotation runs, it
overrides the derived reference, for example to score against an external
ground truth. A misconfigured combination stops the run before any process is
scheduled, with a message naming the three ways out.

## Running on a cluster

The sample configurations are written for the cluster of the manuscript runs.
On any other system three things need attention:

- **The `process { ... }` block and the `executor { ... }` block after it.**
  They submit every task to Slurm (`executor = 'slurm'`) with a queue, a
  quality of service and an account of that cluster (`queue`,
  `clusterOptions`), and their `beforeScript` entries load environment
  modules, point `R_LIBS_USER` at an R library on that cluster and activate a
  conda environment named `py311`. Replace them with the executor, the
  resources and the environment setup of your system; `withLabel: 'r_process'`
  and `withLabel: 'python_process'` are where the R and the Python
  environments of the tasks are prepared.
  [`examples/new_dataset.config`](../examples/new_dataset.config) and
  [`examples/demo-dataset/demo.config`](../examples/demo-dataset/demo.config)
  hold a block for a single machine (`executor = 'local'`, no `beforeScript`:
  the tasks use the R installation and the conda environment active when
  Nextflow is launched).
- **The pathway step.** The process `pathway_analysis_hvg` runs
  `module load CMake` before its R script, so it needs a system with
  environment modules that provides that module. Elsewhere set
  `skip_pathway = true`: `stages_computed.json` then records the pathway
  analysis as skipped, and the decision summary carries no pathway neutrality
  value.
- **`color_list`** has no default and is needed whenever the annotation runs:
  a text file without header, one colour per line, with more lines than cell
  types (`bin/plotters/create_colormap.R` gives each cell type a line of its
  own). The sample configurations name a file that is not part of the
  repository;
  [`examples/demo-dataset/demo_color_list.txt`](../examples/demo-dataset/demo_color_list.txt)
  (ten colours) serves for up to nine cell types.

Executor and environment settings can live in a file of their own, layered on
with a second `-c` so that the dataset config stays free of site settings
([`examples/demo-dataset/demo.cluster.config`](../examples/demo-dataset/demo.cluster.config)
shows the pattern):

```bash
nextflow run run_BISTRO.nf -c my_dataset.config -c my_cluster.config -profile diagnose
```

The memory requests of the sample configurations are sized for datasets of up
to ~730,000 cells and ~9,700 genes after quality control; reduce them for a
smaller panel (see [Hardware](installation.md#hardware)).

## Launcher script

[`examples/run_bistro_local.sh`](../examples/run_bistro_local.sh) is a
launcher to copy and edit:

```bash
cp examples/run_bistro_local.sh my_run.sh
# edit BISTRO_DIR, CONFIG_PATH, WORK_DIR, NXF_CACHE
bash my_run.sh
```

It runs `-profile diagnose` (change it to `-profile full` for the HVG
benchmark and the spatial niche step, or add `--skip_niche false` or
`--skip_goal_metrics false` to its `nextflow run` line), starts each run in
its own launch directory with its own Nextflow home (`NXF_HOME`), so that the
logs and lock files of several datasets do not collide, and forwards exit
codes. It exports
`NXF_WORK`, which sets the work directory only when the configuration does
not: a `workDir` in the configuration, as in every sample configuration,
takes precedence.

## Resuming

With `restore_published = true` (the default), a process whose outputs are
already in `<output_folder_path>/<step>/` restores them by symlink instead of
recomputing; the check is that the files exist, so after a change of
parameters the earlier outputs are restored. The pathway analysis, the
control features, the colour map and the report always run.
`restore_published = false` reruns every process, but the transformation
analysis, the HVG benchmark and the goal metrics still reuse the checkpoints
they keep in the output folder (`evaluation/transformation/checkpoints/`,
`evaluation/hvg_benchmark/checkpoints/`,
`evaluation/goal_metrics/checkpoints/`), and the batch-effect evaluation
reuses its own when the code version matches. A checkpoint of the HVG
benchmark or of the goal metrics is restored or reused only when it holds a
result of the spatial coherence and marker AUROC phase (an `n_clusters`
column and no `error` column); a fraction left with an error row is
recomputed. To recompute everything, write to a new output folder; to
recompute one step, delete its folder under the output folder.

The batch-effect step keeps per-layer checkpoints in
`evaluation/batch_effect/checkpoints/` (one summary, one intercepts table and
one model pickle per layer) and reuses a checkpoint whose `code_version`
matches the running code. To recompute the step with new code, move the
published `evaluation/batch_effect/` folder aside (checkpoints included) and
set `restore_published = false`.

## Scripts of `bin/`

`run_BISTRO.nf` calls every script of `bin/` except seven:
`reduce_dimensions.R`, `do_clustering_banksy.R`, `do_clustering_lou_lei.R`,
`normalization/scran_norm_unoptimized.R` and `plotters/dims_plot.R` are used
by no process, and the first three need R packages that neither installer of
`envs/` installs (Banksy, clustree, scatterpie, SeuratWrappers and
SpatialPCA); `plotters/gsva_plot.R` belongs to the process `gsva_analysis`,
whose call is commented out; `preprocessing/make_fov_map.py` is run by hand
before a run (see [FOV assignment](#fov-assignment)).

| Folder | Contents |
|---|---|
| `bin/preprocessing/` | FOV assignment (`assign_fov.py`) and the FOV map builder (`make_fov_map.py`) |
| `bin/normalization/` | the 11 normalization layers (R and Python) |
| `bin/annotation/` | InSituType (R) and the control features of the store |
| `bin/evaluation/` | batch effect, transformation, HVG benchmark, annotation agreement, spatial niches |
| `bin/plotters/` | UpSet plot, pathway analysis, colour maps |
| `bin/report/` | the HTML report, the decision summary and its constants (`decision_bands.json`) |
| `utils/` | data loading (`data_loader.py`) and statistics helpers (`helpers.py`) |
