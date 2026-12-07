<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/bistro_logo_dark_theme.png">
    <img alt="BISTRO" src="docs/images/bistro_logo.png" width="420">
  </picture>
</h1>

<p align="center"><b>B</b>ias <b>I</b>dentification in Image-based <b>S</b>patial <b>TR</b>anscript<b>O</b>mics</p>

BISTRO is an integrative preprocessing and diagnostic tool for imaging-based
spatial transcriptomics (iST) data. It is a
Nextflow (DSL2) pipeline organized in three layers. The preprocessing layer
runs 11 normalization methods and HVG (highly variable gene) selection in
parallel; the diagnostic layer evaluates each resulting
representation on FOV (field of view) batch effects, mean-variance behaviour,
HVG selection stability, and cell-type-annotation agreement; and the decision
layer bundles all diagnostics into a self-contained HTML report that supports
choosing a pipeline for the dataset and the intended analysis. BISTRO has two
modes of use: applied to a single new dataset and
applied across many datasets, which is how the manuscript characterized its
diagnostics on 21 public slides. The latter is useful mainly for benchmarking new methods.

This repository accompanies the BISTRO manuscript.

## Contents

1. [What a run does](#what-a-run-does)
2. [Repository layout](#repository-layout)
3. [System requirements](#system-requirements)
4. [Installation](#installation)
5. [Demo](#demo)
6. [Instructions for use: a new dataset](#instructions-for-use-a-new-dataset)
7. [Outputs](#outputs)
8. [Reproducing the manuscript results](#reproducing-the-manuscript-results)
9. [Tests](#tests)
10. [Troubleshooting](#troubleshooting)
11. [License](#license)

Further documentation:

- [Installation details](docs/installation.md)
- [Inputs and parameters](docs/usage.md)
- [Outputs](docs/output.md)
- [The runs of the manuscript](docs/manuscript.md)

---

## What a run does

```
PREPROCESSING  filtered.zarr ─► FOV assignment ─► 11 normalizations ─► HVG selection

DIAGNOSTICS    for each normalization:
               • FOV batch effect: linear and mixed-effects models with a FOV random effect
               • variance stabilization: mean-variance behaviour
               • pathway representation of the selected HVGs
               • cell types with InSituType, and their agreement between normalizations
               • goal metrics: spatial coherence and marker AUROC          (full; diagnose: optional)
               • HVG benchmark: clustering stability per HVG fraction      (full)
               • spatial niches with BANKSY, and four niche diagnostics    (full; diagnose: optional)

DECISION       BISTRO_report.html: every diagnostic, opened by a decision summary
```

InSituType assigns each cell a type from a single-cell RNA sequencing
(scRNA-seq) reference; BANKSY clusters the cells on their own and their
neighbours' expression into spatial niches. The normalizations are `none` (raw
counts); `cpm`, `cp10k` and `cp100` (counts scaled to one million, 10,000 and
100 per cell); `tmm` (trimmed mean of M-values); `scran` (pooled size
factors); `deseq2` (median-of-ratios size factors); `areaNorm` (counts divided
by the cell area relative to the median); `scTransform` (Pearson residuals of a
regularized negative binomial model); and `spanorm-logpac` and
`spanorm-pearson` (SpaNorm, a spatially aware normalization, as log
percentile-adjusted counts or as Pearson residuals). `params.normalizations`
runs a subset, which must include `none`.

Two configurations ship as Nextflow profiles:

| Profile | Runs | Tasks | Use |
|---|---|---|---|
| `diagnose` | every diagnostic except the HVG benchmark, the goal metrics and the spatial niches; cell types on the 75% most variable genes (`hvgThreshold`); the goal metrics and the spatial niches can be switched on ([The diagnostic steps](#the-diagnostic-steps)) | 33 | the first run on a new dataset |
| `full` | adds the HVG benchmark, which also computes the goal metrics, and the spatial niches; cell types and pathway representation at every HVG fraction | 108 | comparing normalizations in depth; the 21 benchmark runs of the manuscript |

Task counts are for 11 normalizations, 5 HVG fractions (the 10, 25, 50, 75
and 100% most variable genes of each normalization) and the pathway step on;
with `skip_pathway = true`, as in the template of the dataset config,
`diagnose` runs 32 tasks and `full` 103 ([breakdown](docs/usage.md#profiles)).

### The diagnostic steps

Each step below, except the HVG selection, fills a section of the report and a
block of its decision summary. `diagnose` runs the steps that a first look at
a new dataset needs and leaves the more expensive ones off. The switch of the
last column turns a step off (`true`) or on (`false`); set in the dataset
config or on the command line, it overrides the profile.

| Step | Report section | `diagnose` | `full` | Switch |
|---|---|---|---|---|
| FOV batch effect | FOV batch effect | on | on | `skip_batch_effect` |
| Per-FOV quality-control signals | FOV batch effect | not available | off, optional | `fovSignals.enabled = true`, under `full` only ([details](docs/usage.md#per-fov-quality-control-signals)) |
| Variance stabilization | Variance stabilization | on | on | none, always runs |
| HVG selection | used by the steps below | on | on | none, always runs |
| Cell typing | Cell typing | on, at `hvgThreshold` | on, at every HVG fraction | `skip_annotation` |
| Pathway representation | Normalization by analysis goal | on, at `hvgThreshold` | on, at every HVG fraction | `skip_pathway` |
| Goal metrics | Normalization by analysis goal | off, optional | on, inside the HVG benchmark | `skip_goal_metrics` (under `full` they follow `skip_hvg_bench`) |
| HVG benchmark | HVG selection | off | on | `skip_hvg_bench` |
| Spatial niches | Spatial niches | off, optional | on | `skip_niche` |

What each step computes, for every normalization:

- **FOV batch effect.** A mixed-effects linear model (MELM) of the library
  size of each cell, log(1 + the sum of its values in that normalization),
  with its tissue region as fixed effect and a random intercept per FOV,
  compared with the same model without the FOV term (likelihood-ratio test
  and ΔBIC, the difference in Bayesian information criterion); then the drift
  of the FOV intercepts along the FOV order. The report writes the model
  fitted to each normalization as a formula. Normalizations that give every
  cell the same total (`cpm`, `cp10k`, `cp100`, and `scran` on more than
  50,000 cells, where its size factors are extrapolated in proportion to
  library size) leave no library-size variability to model; the two
  Pearson-residual normalizations (`scTransform`, `spanorm-pearson`) are
  modelled on the mean residual of each cell.
- **Variance stabilization.** For each normalization as it is and after a
  square root or log(x + c) transformation (c from 0.01 to 10; `scTransform`
  and the SpaNorm layers only as they are): how much the
  variance of a gene still depends on its mean expression (the binned
  coefficient of variation; lower is more stable), and how much the first
  principal component follows expression level.
- **HVG selection.** The highly variable genes of each normalization at each
  fraction of `hvg_fractions`. The spatial niches and the agreement between
  cell types use the fraction `hvgThreshold` (the 75% most variable genes by
  default) under both profiles; the cell typing, the pathway step and the
  goal metrics use it under `diagnose` and every fraction under `full`.
- **Cell typing.** InSituType assigns each cell a type from the scRNA-seq
  reference, on the raw counts restricted to the HVGs of each normalization;
  the adjusted Rand index (ARI) between the cell types of every pair of
  normalizations measures how much the normalization changes them. The
  report names the reference and maps the cell types of each normalization
  at `hvgThreshold`.
- **Pathway representation.** The share of each MSigDB (Molecular Signatures
  Database) Hallmark gene set that the HVGs of each normalization retain. A
  normalization is scored by the share of gene sets whose retention lies more
  than 1.5 standard deviations from the mean over all normalizations (lower
  is closer to the consensus), at the HVG fractions below 100%.
- **Goal metrics.** With the pathway score, the measures by which the report
  ranks the normalizations for each analysis goal; for both, higher is
  better:
  - *spatial coherence*, for spatial domains and neighbourhoods: a random
    80% of the cells (`hvg_subsample_frac`) are clustered (Leiden) on the
    HVGs of the normalization, and the measure is the share of the 15 nearest
    spatial neighbours of a cell (`hvg_k_neighbors`) that fall in its own
    cluster, averaged over the cells;
  - *marker AUROC*, for cell typing and marker discovery: on the same cells,
    the five top marker genes of each reference cell type among the HVGs of
    the normalization (Wilcoxon rank-sum test), and how well each separates
    that type from the other cells (AUROC, the area under the receiver
    operating characteristic curve), averaged over the genes and the types.
    The reference cell types are the cell types of the raw counts (`none`)
    at 100% HVGs or, when it is set, the CSV named by `referenceAnnotation`
    ([Reference annotation](docs/usage.md#reference-annotation-for-the-hvg-benchmark)).

  The HVG benchmark computes them as its last phase, at every HVG fraction,
  and the report then ranks on their median over the fractions. Under
  `diagnose`, `skip_goal_metrics = false` computes them alone, at
  `hvgThreshold`, on the subsample, clustering and seeds of the benchmark, so
  their values equal those of the benchmark at that fraction; without
  `referenceAnnotation` it also runs the cell typing at 100% HVGs to obtain
  the reference cell types.
- **HVG benchmark.** For each normalization and HVG fraction: the stability
  of the Leiden clusters when the cells are resampled (bootstrap ARI), the
  gain in stability over random gene sets of the same size, and the goal
  metrics. It is the most expensive step: 55 of the 108 tasks of `full`.
- **Spatial niches.** BANKSY clusters the cells into spatial niches on their
  own expression and that of their neighbours, over a grid of the weight of
  the neighbours (lambda) and the clustering resolution. The niches are
  scored on their spatial continuity, their agreement between
  normalizations and, unless the tissue regions are computational
  (`regions_are_computational = true`), their enrichment within the regions
  and how much they follow the FOVs. The report maps the niches of each
  normalization.

The HVG benchmark and the goal metrics need reference cell types: with
`skip_annotation = true` the run stops before its first task unless
`referenceAnnotation` is set or both steps are off.

To switch the optional steps on under `diagnose`, add them on the command
line

```bash
nextflow run run_BISTRO.nf -c my_dataset.config -profile diagnose --skip_goal_metrics false --skip_niche false
```

or set `skip_goal_metrics = false` and `skip_niche = false` in the `params`
block of the dataset config. The goal metrics add one task per
normalization, and, without `referenceAnnotation`, the cell typing and the
pathway step at 100% HVGs (13 tasks in all); the spatial niches add 12, one
per normalization and one that compares them
([breakdown](docs/usage.md#profiles)). Each niche task requests 4 cores and
64 GB, and each goal-metrics task holds the expression table of one
normalization in memory: scale their `withName` blocks in the dataset config
with the dataset ([2. Write the configuration](#2-write-the-configuration)).

---|---|---|---|---|
| FOV batch effect | FOV batch effect | on | on | `skip_batch_effect` |
| Variance stabilization | Variance stabilization | on | on | none, always runs |
| HVG selection | used by the steps below | on, every HVG fraction | on, every HVG fraction | none, always runs |
| Cell typing | Cell typing | on, at `hvgThreshold` | on, at every HVG fraction | `skip_annotation` |
| Pathway representation | Normalization by analysis goal | on, at `hvgThreshold` | on, at every HVG fraction | `skip_pathway` |
| Goal metrics | Normalization by analysis goal | off, optional | inside the HVG benchmark | `skip_goal_metrics` |
| HVG benchmark | HVG selection | off | on | `skip_hvg_bench` |
| Spatial niches | Spatial niches | off, optional | on | `skip_niche` |

What each step computes, for every normalization:

- **FOV batch effect.** A mixed-effects linear model (MELM) of the library
  size of each cell, with its tissue region as fixed effect and a random
  intercept per FOV, compared with the same model without the FOV term
  (likelihood-ratio test and ΔBIC, the difference in Bayesian information
  criterion); then the drift of the FOV intercepts along the FOV order. The
  report writes the model fitted to each normalization as a formula.
  Normalizations that give every cell the same total (`cpm`, `cp10k`,
  `cp100`, and `scran` when its size factors are proportional to library
  size) leave no library-size variability to model; the two Pearson-residual
  normalizations are modelled on the mean residual of each cell.
- **Variance stabilization.** For each transformation of each normalization,
  how much the variance of a gene still depends on its mean expression (the
  binned coefficient of variation), and how much the first principal
  component follows expression level.
- **HVG selection.** The highly variable genes at each fraction of
  `hvg_fractions`. The steps below work on them; under `diagnose` on the
  fraction `hvgThreshold` (the 75% most variable genes by default).
- **Cell typing.** InSituType assigns each cell a type from the scRNA-seq
  reference, on the raw counts restricted to the HVGs of each normalization;
  the adjusted Rand index (ARI) between the cell types of every pair of
  normalizations measures how much the normalization changes them. The
  report names the reference and maps the cell types of each normalization.
- **Pathway representation.** The share of each MSigDB (Molecular Signatures
  Database) Hallmark gene set that the HVGs of each normalization retain; a
  normalization is scored by the share of gene sets whose retention departs
  from that of the other normalizations by more than 1.5 standard
  deviations.
- **Goal metrics.** The two measures with which the report compares the
  normalizations by analysis goal:
  - *spatial coherence*, for spatial domains and neighbourhoods: the cells
    are clustered (Leiden) on the HVGs of the normalization, and the measure
    is the share of the 15 nearest spatial neighbours of a cell
    (`hvg_k_neighbors`) that fall in its own cluster, averaged over the cells;
  - *marker AUROC*, for cell typing and marker discovery: how well the five
    top marker genes of each reference cell type separate that type from the
    other cells (AUROC, the area under the receiver operating characteristic
    curve), averaged over the types. The reference cell types are those of
    the raw counts (`none`) at 100% HVGs, or `referenceAnnotation` when it
    is set.

  They are phase 4 of the HVG benchmark. Under `full` the benchmark computes
  them at every HVG fraction. Under `diagnose`, `skip_goal_metrics = false`
  computes them alone, at `hvgThreshold`, with the subsample, clustering and
  seeds of the benchmark, so their values equal those of the benchmark at
  that fraction; without `referenceAnnotation` it also runs the cell typing
  at 100% HVGs to obtain the reference cell types.
- **HVG benchmark.** For each normalization and HVG fraction: the stability
  of the Leiden clusters when the cells are resampled (bootstrap ARI), the
  gain in stability over random gene sets of the same size, and the goal
  metrics. It is the most expensive step: 55 of the 108 tasks of `full`.
- **Spatial niches.** BANKSY clusters the cells into spatial niches on their
  own expression and that of their neighbours, over a grid of the weight of
  the neighbours (lambda) and the clustering resolution. The niches are
  scored on their spatial continuity, their agreement between
  normalizations and, unless the tissue regions are computational
  (`regions_are_computational = true`), their enrichment within the regions
  and how much they follow the FOVs. The report maps the niches of each
  normalization.

To switch the optional steps on under `diagnose`, add them on the command
line

```bash
nextflow run run_BISTRO.nf -c my_dataset.config -profile diagnose --skip_goal_metrics false --skip_niche false
```

or set `skip_goal_metrics = false` and `skip_niche = false` in the `params`
block of the dataset config. The goal metrics add one task per
normalization to the 33 of `diagnose`, and, without `referenceAnnotation`, the
cell typing and the pathway step at 100% HVGs (13 tasks in all); the spatial
niches add 12 ([breakdown](docs/usage.md#profiles)).

---

## Repository layout

```
run_BISTRO.nf       the workflow
nextflow.config     the profiles diagnose and full
sample_configs/     configurations of the 22 runs of the manuscript
examples/           new_dataset.config (template), tissue_regions_example.csv, the demo,
                    a launcher script
bin/, utils/        the Python and R scripts of the workflow
reference/          benchmark values of the decision summary
envs/               the Python and R environments
tests/              unit tests
docs/               documentation beyond this README
```

---

## System requirements

| | Tested | Expected to work |
|---|---|---|
| Operating system | Rocky Linux 9.7, x86_64 | any x86_64 Linux; macOS and Windows (through WSL2, the Windows Subsystem for Linux) untested |
| Nextflow | 24.04.4 | 23.04 to 24.04; newer releases untested |
| Java | 11.0.20 and 17.0.6 | 11 or newer |
| conda | 23.7.4 | any recent conda or Mamba |
| Python | 3.11.8 | 3.11 |
| R and Bioconductor | 4.4.2 and 3.20 | 4.4 and 3.20 |

No special hardware is needed (no GPU, graphics processing unit). Memory grows
with cells × genes:

| Dataset | Cores | Memory | Disk |
|---|---|---|---|
| Demo: 2,000 cells × 200 genes | 2 to 4 | 8 GB (peak 2.4 to 2.7 GiB) | ~130 MB |
| ~100,000 cells × 300 to 1,000 genes | 4 to 8 | 32 to 64 GB | ~50 GB |
| Manuscript datasets: up to ~730,000 cells × ~9,700 genes | 8 or more | 256 or 512 GB for most steps; 768 GB for scran and SpaNorm | 100 to 400 GB |

---

## Installation

BISTRO is a Nextflow workflow over Python and R scripts: nothing is compiled,
and the commands below need no administrator rights.

1. **Clone the repository**
   ```bash
   git clone https://github.com/digitalpathologybern/BISTRO.git
   cd BISTRO
   ```
2. **Python environment**, with the Java that Nextflow needs
   ```bash
   conda create -n bistro -c conda-forge python=3.11.8 setuptools=69.1.0 numpy=1.26.4 packaging=24.1 openjdk=17
   conda activate bistro
   pip install --no-deps -r envs/requirements-lock.txt
   ```
   `--no-deps` is required: the lock file pins every package BISTRO needs at
   the version of the manuscript environment, which pip's resolver would
   otherwise change ([why](docs/installation.md#python-packages)).
3. **Nextflow**, the workflow manager that runs BISTRO: it starts every step of
   a run as a task, on this machine or through a cluster scheduler. This puts
   the tested release into the environment (on a cluster,
   `module load Nextflow` instead):
   ```bash
   export NXF_VER=24.04.4
   curl -s https://get.nextflow.io | bash
   mv nextflow "$CONDA_PREFIX/bin/"
   conda env config vars set NXF_VER=24.04.4   # keeps this release whenever bistro is active
   ```
4. **R 4.4 and the libraries its packages load**: R from
   [CRAN](https://cloud.r-project.org), the Comprehensive R Archive Network, or
   a module on a cluster, and the development files of GLPK, ImageMagick
   (Magick++), libxml2, libcurl, OpenSSL and ICU, from the package manager of
   the system or as modules
   ([package names](docs/installation.md#system-libraries)).
5. **R packages**
   ```bash
   Rscript envs/install_R_packages.R
   ```
   This installs the current CRAN and Bioconductor releases and InSituType at
   the commit of the manuscript. For the exact versions of the manuscript
   environment, run `Rscript envs/install_R_packages_pinned.R` instead.
6. **Check**
   ```bash
   Rscript envs/install_R_packages.R --check
   ```
   It reports the packages that are missing and those that are installed but
   do not load, which points to a missing system library.

**Typical install time** on a desktop: about 2 minutes for the Python
environment and 1 to 3 hours for the R packages, which build from source on
Linux (15 to 30 minutes where CRAN and Bioconductor ship binaries, as on
macOS).

Package versions, the pinned R environment and clusters with environment
modules: [docs/installation.md](docs/installation.md).

---

## Demo

[`examples/demo-dataset/`](examples/demo-dataset/) holds a simulated dataset
with a known ground truth: 2,000 cells, 200 genes, five cell types, 40 marker
genes, a FOV effect on library size and a drift of that effect along the
acquisition order.

```bash
conda activate bistro
bash examples/demo-dataset/run_demo.sh
```

The script generates the inputs, builds the InSituType reference, runs BISTRO
with `-profile full` and checks the outputs against the ground truth.

- **Run time:** 11 to 21 minutes on 4 cores of an AMD EPYC 7742 server; peak
  memory 2.4 to 2.7 GiB; 67 Nextflow tasks (two HVG fractions, no pathway
  step).
- **Output:** `examples/demo-dataset/demo_output/`, with the report
  `BISTRO_report.html`. The check ends with
  `24 passed, 0 failed, 4 informational, 0 skipped`.

On a Slurm cluster, `sbatch examples/demo-dataset/run_demo_slurm.sbatch` runs
the same steps in one job. Its partition, modules and conda environment
(`py311`) are those of the cluster of the University of Bern, and it reads two
variables exported before `sbatch`, `BISTRO_HPC_WORKSPACE` and
`BISTRO_R_LIBS`; on another cluster, adapt it and `demo.cluster.config` first.
[`examples/demo-dataset/README.md`](examples/demo-dataset/README.md) describes
each check and its pass criterion.

---

## Instructions for use: a new dataset

### 1. Prepare the inputs

| Input | Required | Format |
|---|---|---|
| Expression | yes | a quality-controlled [SpatialData](https://spatialdata.scverse.org) zarr archive (below); BISTRO filters no cells or genes |
| Tissue regions | yes | `.csv` with the cell IDs in a `cell_ID` column (or in its first, unnamed column) and the region of each cell in a `tissue_annotations` column ([example](examples/tissue_regions_example.csv)), or a QuPath `.geojson`; the fixed effect of the batch-effect model |
| scRNA-seq reference | for the cell types; without one, set `skip_annotation = true` | `.RData` holding `profile_matrix` (genes × cell types, mean expression on the linear scale), or a Seurat `.rds` with a `CellType` column |
| H&E (hematoxylin and eosin) alignment | optional, for a `.geojson` drawn on a separate H&E image | 3 × 3 affine matrix, headerless CSV |

The archive needs the table `tables['filtered']` with:

- `X`: raw integer counts, cells × genes, neither normalized nor
  log-transformed, without the negative-control probes;
- `var_names`: unique gene symbols that match the reference;
- the `obs` index: unique cell IDs;
- `obs` columns `x_local_um`, `y_local_um`, `x_global_um`, `y_global_um` and
  `area_um2`, in micrometers;
- `obs` column `total_counts_Negative`, the per-cell sum of the
  negative-control counts, when the cell types are annotated;
- `obs` column `fov` on platforms with native FOVs (CosMx), numbered in
  acquisition order. Without it, BISTRO rasterizes FOVs from the local
  coordinates;
- optionally the raw table `tables['table']` with the control probes, from
  which BISTRO counts the negative-control features itself.

Check an archive before a long run, in the `bistro` environment:

```python
import numpy as np
import spatialdata as sd
t = sd.SpatialData.read("filtered.zarr").tables["filtered"]
needed = ["x_local_um", "y_local_um", "x_global_um", "y_global_um", "area_um2",
          "total_counts_Negative",  # for the cell types
          "fov"]                    # CosMx only
print("missing:", [c for c in needed if c not in t.obs.columns])
x = t.X[:1000]
x = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
print("integer counts:", bool((x == np.round(x)).all()),
      "| unique genes:", t.var_names.is_unique, "| unique cells:", t.obs_names.is_unique)
```

[`make_demo_dataset.py`](examples/demo-dataset/make_demo_dataset.py) builds a
valid archive from scratch, and
[`make_demo_reference.R`](examples/demo-dataset/make_demo_reference.R) saves a
genes × cell types table of mean expression as the `.RData` reference. Without
pathologist regions, computational region labels can serve as
`tissue_annotations`; then set `regions_are_computational = true`. On Xenium,
`bin/preprocessing/make_fov_map.py` recovers the native FOVs from the
transcript table ([FOV assignment](docs/usage.md#fov-assignment)). The full
schema is in [docs/usage.md](docs/usage.md#inputs).

### 2. Write the configuration

```bash
cp examples/new_dataset.config my_dataset.config
```

Fill in the values marked `<...>`:

| Parameter | Value |
|---|---|
| `zarrFile`, `tissueAnnotation`, `scReferenceFile` | absolute paths of the inputs (`heAlignmentPath` stays `''` unless the `.geojson` was drawn on a separate H&E image) |
| `datasetName`, `output_folder_path` | name of the dataset, without spaces; absolute path of the results folder |
| `technology` | `CosMx`, `Xenium` or `MERSCOPE` |
| `pixelSize` | micrometers per image pixel, which scales a `.geojson`: `0.12` on CosMx, `0.2125` on Xenium, `0.1` on MERSCOPE |
| `separate_fovs` | SpaNorm per FOV (`'1'`) or over the whole slide (`'0'`): `'1'` on CosMx and on Xenium 5,000-plex panels, `'0'` otherwise |
| `negative_features` | number of negative-control features summed in `total_counts_Negative`, for example 10 on CosMx 1,000-plex, 20 on Xenium 300-plex, 50 on the CosMx whole transcriptome; `''` to count them in `tables['table']` |

- Write every path in full: the tasks run in their own folders under `work/`,
  where a relative path does not resolve.
- `color_list` names a text file with one colour per line and more lines than
  cell types; the default of the template has ten colours, enough for nine
  cell types.
- The pathway step runs `module load CMake` and downloads the MSigDB
  (Molecular Signatures Database) gene sets at its first use, so the template
  switches it off (`skip_pathway = true`); set it to `false` on a system with
  environment modules and network access.
- The template runs every task on this machine with 2 cores and 32 GB, the
  spatial niche step of `-profile full` included through its own
  `withName: 'niche_identification'` block (by itself the step requests 4 cores
  and 64 GB). Nextflow refuses a task that asks for more than the machine has:
  scale both blocks with the dataset ([System requirements](#system-requirements));
  on a cluster, replace the `process` block
  ([docs/usage.md](docs/usage.md#running-on-a-cluster)).

Every other parameter is described in [docs/usage.md](docs/usage.md#parameters).

### 3. Run

```bash
conda activate bistro
nextflow run run_BISTRO.nf -c my_dataset.config -profile diagnose
```

Start with `diagnose`; add the goal metrics and the spatial niches to it
when the analysis needs them, or run `full` to compare the normalizations in
depth through the HVG benchmark
([The diagnostic steps](#the-diagnostic-steps)). Running the same command
again restores the steps whose outputs are already in the output folder
instead of recomputing them, so a step switched on later (the goal metrics,
the spatial niches, or `full` after `diagnose`) is added in the same folder.
After changing a parameter, write to a new `output_folder_path`: some steps
reuse the checkpoints they keep in the output folder even with
`restore_published = false` ([Resuming](docs/usage.md#resuming)).

### 4. Read the report

Open `<output_folder_path>/BISTRO_report.html`. It opens with the decision
summary: each diagnostic of the dataset positioned against the 21 benchmark
slides and, where the manuscript gives one, a band and a recommended action
(Supplementary Table 1 of the manuscript). `decision_summary.csv` holds the
same rows.

---

## Outputs

```
<output_folder_path>/
├── BISTRO_report.html      # every diagnostic of the dataset, opened by the decision summary
├── decision_summary.csv    # the decision summary as a table
├── stages_computed.json    # the stages that ran and those the configuration skipped
├── color_palette.csv       # the colour given to each cell type
├── norm/                   # normalized matrices, one CSV per normalization
├── hvg/                    # HVG tables and selections per normalization and fraction
├── annotation/             # InSituType cell types per HVG fraction
├── pathway/                # share of each MSigDB Hallmark gene set and 3CA (Curated Cancer Cell Atlas) metaprogram retained by the HVGs
├── plots/                  # UpSet plots of the HVG selections; pathway plots
└── evaluation/             # batch_effect/, transformation/, hvg_benchmark/,
                            # annotation_agreement/, niche/; goal_metrics/ when the
                            # goal metrics run without the HVG benchmark
```

What each table holds: [docs/output.md](docs/output.md).

---

## Reproducing the manuscript results

[`sample_configs/`](sample_configs/) holds the configuration of each of the 22
runs of the manuscript: the 21 benchmark slides and the in-house tissue
microarray (TMA). Each run is one invocation with `-profile full`:

```bash
for cfg in sample_configs/*.config; do
    nextflow run run_BISTRO.nf -c "$cfg" -profile full
done
```

The in-house configuration switches the HVG benchmark and the spatial niches
off itself. The paths of these configurations (`zarrFile`, `scReferenceFile`,
`tissueAnnotation`, `color_list`, `output_folder_path`, `workDir`) and their
`process` and `executor` blocks belong to the Slurm cluster of the manuscript
runs: repoint and replace them for your system as described in
[docs/usage.md](docs/usage.md#running-on-a-cluster). On that
cluster, each benchmark run took 11 to 52 hours (median 16).
[BISTRO-benchmark](https://github.com/digitalpathologybern/BISTRO-benchmark)
builds the cross-dataset tables, the reference table of the decision summary
and the data panels of the figures from the run folders. The configurations,
references, random seeds and launch settings are described in
[docs/manuscript.md](docs/manuscript.md).

---

## Tests

```bash
pip install pytest
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest -q tests
```

The 104 unit tests run on synthetic data, without network access, in one to two
minutes; the three thread variables keep them fast on machines with many
cores.

---

## Troubleshooting

| Symptom | Cause |
|---|---|
| `Unable to parse config file` with `Unexpected input` | a `<...>` value of the template is still in place |
| `argument --technology: invalid choice` | `technology` must be exactly `CosMx`, `Xenium` or `MERSCOPE` |
| `Process requirement exceeds available memory` (or `CPUs`) | a task requests more than the machine has: lower `cpus` and `memory` in the `process` block and, for `-profile full`, in its `withName: 'niche_identification'` block |
| R stops with `unable to load shared object` ... `cannot open shared object file` | a missing system library: run `Rscript envs/install_R_packages.R --check` |
| `Importing the numpy C-extensions failed` | `PYTHONPATH` set by environment modules shadows the conda environment: launch with `env -u PYTHONPATH nextflow run ...` |
| `module: command not found` in `pathway_analysis_hvg` | no environment modules: set `skip_pathway = true` |
| `cannot take a sample larger than the population` in `cell_type_to_colormap` | `color_list` needs more lines than there are cell types |
| Annotation stops with `no negative-control counts` | `total_counts_Negative` is missing or zero, or the number of negative-control features is unknown: add the column, set `negative_features`, or set `allow_no_background = true` (or `skip_annotation = true`) |
| Annotation stops with `negative_features = N, but the store lists M negative-control features` | the configuration and the raw table of the archive disagree: correct `negative_features` |
| `WARN: params.normalizations: '...' is not implemented and is skipped` | a normalization name BISTRO does not know; the warning lists the available names |
| `-profile diagnose` still runs the HVG benchmark, or `-profile full` skips it or the niches | the configuration sets `skip_hvg_bench` or `skip_niche` itself, which overrides the profile (as `sample_configs/TMA_1404.config` does): remove the line |

---

## License

MIT (see [`LICENSE`](LICENSE)). BISTRO calls third-party methods that carry
their own licenses (among them edgeR, DESeq2, scran, SpaNorm,
Seurat/SCTransform and InSituType); check their terms before redistributing
them with BISTRO.
