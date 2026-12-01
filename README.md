# BISTRO

**B**ias **I**dentification in Image-based **S**patial **TR**anscript**O**mics

BISTRO is an integrative preprocessing and diagnostic tool for imaging-based
spatial transcriptomics (iST) data: CosMx, Xenium, and MERSCOPE. It is a
Nextflow (DSL2) pipeline organized in three layers. The preprocessing layer
runs 11 normalization methods and HVG (highly variable gene) selection in
parallel on the same dataset; the diagnostic layer evaluates each resulting
representation on FOV (field of view) batch effects, mean-variance behaviour,
HVG selection stability, and cell-type-annotation agreement; and the decision
layer bundles all diagnostics into a self-contained HTML report that supports
choosing a pipeline for the dataset and the intended analysis. BISTRO has two
modes of use: applied to a single new dataset, which is its intended use, and
applied across many datasets, which is how the manuscript characterized its
diagnostics on 21 public slides.

This repository accompanies the BISTRO manuscript and contains the full,
reproducible pipeline used to generate the results.

---

## Table of contents

1. [Pipeline overview](#pipeline-overview)
2. [Repository layout](#repository-layout)
3. [System requirements](#system-requirements)
4. [Installation](#installation)
5. [Demo](#demo)
6. [Input data](#input-data)
7. [Configuration](#configuration)
8. [Instructions for use](#instructions-for-use)
9. [Outputs](#outputs)
10. [Resuming / caching](#resuming--caching)
11. [Reproducing the manuscript results](#reproducing-the-manuscript-results)
12. [License](#license)

---

## Pipeline overview

```
PREPROCESSING LAYER
  filtered.zarr ──► readZarr ──► assignFOV ──┬──► 11 normalizations (parallel)
                                              └──► HVG selection ──► UpSet plot

DIAGNOSTIC LAYER (one evaluation per normalization layer)
  • FOV batch-effect (OLS / MELM), optionally the per-FOV quality-control signals
  • Transformation / variance stabilization
  • HVG benchmark (per layer × fraction)
  • Pathway representation of the selected HVGs
  • InSituType cell-type annotation ──► annotation agreement (ARI)
  • Spatial niche identification (BANKSY) ──► four niche diagnostics

DECISION LAYER
  BISTRO_report.html: all diagnostics for this dataset in one report,
  to be read with the manuscript's recommendations (Supplementary Table 1)
```

Short names in the diagram and in the rest of this README: OLS, ordinary
least squares; MELM, mixed-effects linear model; LRT, likelihood-ratio test;
BIC, Bayesian information criterion; ARI, adjusted Rand index; NMI,
normalized mutual information; AUROC, area under the receiver operating
characteristic curve; GSVA, gene set variation analysis; QC, quality control;
TMA, tissue microarray; REML, restricted maximum likelihood; τ², the variance
of the FOV random intercepts of the mixed-effects model.

Normalizations evaluated: `none`, `cpm`, `cp10k`, `cp100`, `tmm`, `scran`,
`deseq2`, `areaNorm`, `scTransform`, `spanorm-logpac`, `spanorm-pearson`.
Which of them run is set by `params.normalizations` (default: all eleven;
`none` is mandatory), and every downstream step follows the layers produced.

BISTRO ships two configurations as Nextflow profiles: `diagnose`, the
lightweight diagnostic configuration recommended for a new dataset (no HVG
benchmark, no spatial niche identification, annotation only at the configured
HVG threshold, `hvgThreshold`, 0.75 by default), and `full`, which adds the
HVG benchmark and the spatial niche identification and annotates at every HVG
fraction. The 21 benchmark runs of the manuscript use `full`. See
[Configurations](#configurations-the-diagnose-and-full-profiles).

All spatial coordinates are in **micrometers (µm)** throughout the pipeline.

---

## Repository layout

```
.
├── run_BISTRO.nf              # Top-level Nextflow workflow
├── nextflow.config            # The two profiles, diagnose and full
├── sample_configs/            # One .config per dataset
│   └── fov_order/             # FOV order tables of two CosMx slides (fovOrderPath)
├── bin/
│   ├── preprocessing/         # FOV assignment (assign_fov.py); make_fov_map.py builds a Xenium FOV map and is run by hand
│   ├── normalization/         # The 11 normalization layers (R + Python); scran_norm_unoptimized.R is not called by the workflow
│   ├── annotation/            # InSituType (R), control features of the store
│   ├── evaluation/            # Batch effect, transformation, HVG benchmark, annotation agreement, spatial niches
│   ├── plotters/              # UpSet, pathway, colormaps; gsva_plot.R (GSVA, call commented out in the workflow) and dims_plot.R are not called
│   ├── report/                # HTML report generator, decision summary, decision_bands.json
│   ├── find_hvg.py
│   ├── save_expression_matrix.py
│   ├── reduce_dimensions.R           # not called by the workflow
│   ├── do_clustering_banksy.R        # not called by the workflow
│   └── do_clustering_lou_lei.R       # not called by the workflow
├── utils/
│   ├── data_loader.py         # SpatialData I/O, layers, FOV merging, tissue annotations
│   └── helpers.py             # Stats helpers, FOV rasterization, layer-name parsing
├── envs/
│   ├── requirements-lock.txt         # Exact pins, the install path
│   ├── environment.yml               # Readable list of direct dependencies
│   ├── install_R_packages.R          # R dependency installer and checker
│   ├── install_R_packages_pinned.R   # Installs the R packages of R_packages_installed.csv at the listed versions
│   ├── R_packages_installed.csv      # The 345 R packages of the manuscript environment: version, source, commit
│   ├── R_packages.csv                # All 371 R installations (345 packages), provenance only
│   └── python_packages.csv           # All 447 Python distributions of the manuscript environment, provenance only
├── reference/
│   └── benchmark_reference_<date>.csv   # benchmark values for the report's decision summary (+ .json sidecar)
├── examples/
│   ├── run_bistro_local.sh    # Sample bash launcher (see below)
│   └── demo-dataset/          # Self-contained simulated demo (see below)
│       ├── make_demo_dataset.py
│       ├── make_demo_reference.R
│       ├── check_demo.py
│       ├── demo.config
│       ├── demo.cluster.config
│       ├── run_demo.sh
│       ├── run_demo_slurm.sbatch
│       └── ground_truth.json
├── tests/                     # Unit tests (pytest) on synthetic data
├── LICENSE
├── .gitignore
└── README.md
```

`run_BISTRO.nf` calls every script of `bin/` except seven. No process uses
`reduce_dimensions.R`, `do_clustering_banksy.R`, `do_clustering_lou_lei.R`,
`normalization/scran_norm_unoptimized.R` and `plotters/dims_plot.R`; the first
three need R packages that neither installer of `envs/` installs (Banksy,
clustree, scatterpie, SeuratWrappers and SpatialPCA). `plotters/gsva_plot.R`
belongs to the process `gsva_analysis`, whose call is commented out in the
workflow. `preprocessing/make_fov_map.py` is run by hand before a run (see
[FOV assignment](#fov-assignment)).

---

## System requirements

### Operating system

BISTRO is a Nextflow pipeline and has no OS-specific code, but it has only
been tested on Linux.

| | |
|---|---|
| **Tested on** | Rocky Linux 9.7 (Blue Onyx), kernel 5.14.0, x86_64 |
| Expected to work | Any x86_64 Linux with the dependencies below; macOS (Intel or Apple silicon), untested |
| Windows | Not supported directly. Use the Windows Subsystem for Linux (WSL2) with a Linux distribution, untested |

### Core software

| Component | Minimum | Tested with |
|---|---|---|
| Nextflow | 23.04 (DSL2) | **24.04.4** |
| Java | 11 | **11.0.20** and **17.0.6** |
| Python | 3.11 | **3.11.8** |
| R | 4.4 | **4.4.2** |
| Bioconductor | 3.20 | **3.20** |

### Python packages

Installed from [`envs/requirements-lock.txt`](envs/requirements-lock.txt),
which pins 112 packages including transitive dependencies; the conda step of
the [installation](#4-python-environment) provides Python, setuptools, numpy
and packaging. [`envs/environment.yml`](envs/environment.yml) is a readable
summary of the ~20 packages BISTRO imports directly, not an install file.
[`envs/python_packages.csv`](envs/python_packages.csv) records all 447
distributions of the environment that produced the manuscript results; it is a
provenance record, not an install list.

| Package | Version | | Package | Version |
|---|---|---|---|---|
| numpy | 1.26.4 | | scanpy | 1.10.2 |
| pandas | 2.0.0 | | statsmodels | 0.14.2 |
| scipy | 1.13.1 | | scikit-learn | 1.5.0 |
| anndata | 0.10.8 | | matplotlib | 3.9.0 |
| spatialdata | 0.2.6 | | geopandas | 1.0.0 |
| zarr | 2.15.0 | | shapely | 2.0.4 |
| numcodecs | 0.12.1 | | python-igraph | 0.11.8 |
| xarray | 2024.11.0 | | leidenalg | 0.10.2 |
| tqdm | 4.66.4 | | upsetplot | 0.9.0 |
| pybanksy | 1.3.4 | | | |

> **On pandas, and why the install needs `--no-deps`.** The environment that
> produced the manuscript results holds pandas 2.0.0 together with
> xarray 2024.11.0, and xarray 2024.11.0 declares `pandas>=2.1`. It runs
> correctly, because the spatialdata code paths BISTRO exercises never touch
> the pandas 2.1 API, but pip will not construct that combination: every
> xarray at or above the `>=2024.10.0` floor spatialdata requires wants
> pandas 2.1 or newer. Since pandas 2.0.0 is the version every published
> result was computed on, it is held and pip's resolver is bypassed with
> `--no-deps`. This is why `requirements-lock.txt` must list every transitive
> dependency, and why it should be regenerated with `pip freeze` rather than
> edited by hand.

### R packages

Full manifest of the 345 packages R loads in
[`envs/R_packages_installed.csv`](envs/R_packages_installed.csv) (the pinned
installer reads it): version, source (base R, CRAN, Bioconductor or GitHub)
and, for the three packages installed from GitHub, the commit.
[`envs/R_packages.csv`](envs/R_packages.csv) lists all 371 installations, 26
packages being present both in the R module and in the user library. The ones
that matter:

| Package | Version | Role |
|---|---|---|
| SpaNorm | 1.0.0 | spatially aware normalization |
| InSituType | 2.0, commit `f3ef0dd` | cell-type annotation |
| scran | 1.34.0 | pooling-based size factors |
| DESeq2 | 1.46.0 | median-of-ratios size factors |
| edgeR | 4.4.2 | TMM (trimmed mean of M-values) size factors |
| Seurat | 5.5.0 | SCTransform |
| sctransform | 0.4.3 | regularized negative binomial |
| SingleCellExperiment | 1.28.1 | data structure |
| SpatialExperiment | 1.16.0 | data structure |
| limma | 3.62.2 | linear modelling |
| GOfuncR | 1.26.0 | pathway analysis (optional) |
| msigdbr | 26.1.0 | gene sets (optional) |

InSituType is distributed through GitHub. Its `DESCRIPTION` file gives the
version 2.0; the manuscript results were computed with commit
`f3ef0dd0814318d74675e6a613fad3ef7f1e23a1` of `Nanostring-Biostats/InSituType`,
and both installers install that commit.

msigdbr 26.1.0 ships no gene sets. At its first use it downloads the MSigDB
(Molecular Signatures Database) 2026.1 archive into the R cache directory of
the user (`tools::R_user_dir("msigdbr", "cache")`), so the pathway step needs
network access once per user account.

### System libraries

Several R packages link against C/C++ libraries that must be present at
**load** time, not just at install time. When one is missing the R package
installs fine and then fails to load, which is easy to misread as a missing
package.

| Library | Needed by | Debian/Ubuntu | Symptom if absent |
|---|---|---|---|
| GLPK | igraph → Seurat, scran | `libglpk-dev` | `libglpk.so.40: cannot open shared object file` |
| ImageMagick (Magick++) | magick → SpatialExperiment | `libmagick++-dev` | `libMagick++-7...: cannot open shared object file` |
| libxml2 | XML, xml2 | `libxml2-dev` | fails at install |
| libcurl | curl → msigdbr, magick | `libcurl4-openssl-dev` | fails at install |
| OpenSSL | openssl → httr → Seurat | `libssl-dev` | fails at install |
| ICU | stringi | `libicu-dev` | `libicui18n.so...: cannot open shared object file`. Optional at install: without it stringi builds its bundled ICU |

Check all R dependencies, and distinguish "not installed" from "installed but
not loadable", with:

```bash
Rscript envs/install_R_packages.R --check
```

On a high-performance computing (HPC) cluster with environment modules these
are usually just modules you have not loaded; see
[`examples/demo-dataset/demo.cluster.config`](examples/demo-dataset/demo.cluster.config)
for the exact set used here. The configurations in
[`sample_configs/`](sample_configs/) also load a GDAL and a UDUNITS module. No
R package of the manifest links against these two libraries, so the table does
not list them. That module sequence is specific to the cluster of the runs:
there the ICU and ImageMagick modules replace the ICU version R itself links
against, the GDAL module loaded after them brings it back, and R does not start
without that line.

### Hardware

**No non-standard hardware is required.** There is no GPU code path, and no
dependency on any accelerator, interconnect, or specialised storage. Any
x86_64 machine will do.

Memory is the binding constraint, and it scales with cells × genes:

| Workload | Cores | Memory | Disk |
|---|---|---|---|
| **Demo** (2,000 cells × 200 genes) | 2 to 4 | **8 GB** is ample; measured peak 2.4 to 2.7 GiB | ~200 MB |
| Small panel (~10⁵ cells × 300 to 1,000 genes) | 4 to 8 | 32 to 64 GB | ~50 GB |
| Manuscript datasets (up to ~730,000 cells and ~9,700 genes after quality control) | 8 or more; a task requests 1 to 8 | **256 or 512 GB** for most steps, and **768 GB** for scran and SpaNorm | 100 to 400 GB per dataset |

The demo runs comfortably on any modern laptop. The manuscript datasets do
not: they were run on an HPC cluster, and the core and memory figures above
are what a run of a configuration in [`sample_configs/`](sample_configs/)
requests per step: 2 cores by default, 6 for scran and SpaNorm, 2 or 4 for
the HVG benchmark, 8 for the spatial niche step in eleven configurations and
4 in the others, and 1 for two small tasks (`control_features` and
`niche_pairwise_ari`). The 4 cores of the niche step and the 1 core of the two
small tasks are the requests written in `run_BISTRO.nf`; the configurations
set every other figure. Normalized matrices are written as dense CSV, which
is what drives the disk figures. A single 18k-plex layer is 20 to 32 GB.

---

## Installation

There is nothing to compile: BISTRO is a Nextflow workflow over Python and R
scripts. Installation is entirely a matter of providing the interpreters and
their packages.

### 1. Clone

```bash
git clone https://github.com/digitalpathologybern/BISTRO.git
cd BISTRO
```

### 2. Nextflow and Java

```bash
curl -s https://get.nextflow.io | bash
chmod +x nextflow && sudo mv nextflow /usr/local/bin/
```

On a cluster, `module load Nextflow` instead. Nextflow needs Java 11 or newer
already on `PATH`.

### 3. System libraries

Install the libraries listed under
[System libraries](#system-libraries) *before* the R packages, since several will
not build without them. On Debian/Ubuntu:

```bash
sudo apt-get install -y libglpk-dev libmagick++-dev libxml2-dev \
    libcurl4-openssl-dev libssl-dev libicu-dev
```

### 4. Python environment

```bash
conda create -n bistro -c conda-forge python=3.11.8 setuptools=69.1.0 numpy=1.26.4 packaging=24.1
conda activate bistro
pip install --no-deps -r envs/requirements-lock.txt
```

**`--no-deps` is required, not optional.** It bypasses pip's dependency
resolver, which is the only way to reproduce the environment the manuscript
results were computed on; see the note on pandas under
[Python packages](#python-packages). Because `--no-deps` installs exactly the
lines in the lock file and nothing else, that file lists all 112 packages it
installs, transitive ones included. setuptools, numpy and packaging are not in
it: the conda command installs them, which is why it names them.

### 5. R packages

```bash
Rscript envs/install_R_packages.R
```

This installs the pipeline's direct dependencies from CRAN and Bioconductor
at their current versions, and InSituType from GitHub at the commit the
manuscript results were computed with; CRAN and Bioconductor resolve the
transitive dependencies. Add `--optional` to include `scGSVA`, also at its
recorded commit; it is needed only for the GSVA (gene set variation analysis)
step, whose call is commented out in `run_BISTRO.nf`.

To reproduce the manuscript environment instead, install the versions it was
computed with: `Rscript envs/install_R_packages_pinned.R` (R 4.4.2,
Bioconductor 3.20; `--check` only reports what is missing, at another version
or at another commit). It reads `envs/R_packages_installed.csv`, the 345
packages R loaded in that environment, and installs each one from the source
the file names: CRAN packages at the listed version, Bioconductor packages
through the release (3.20; GO.db is recorded at release 3.18), and the three
GitHub packages (InSituType, scGSVA, peakRAM) at the listed commit.
`envs/R_packages.csv` records all 371 installations present there (26 packages
in two libraries); it is a provenance record, not an install list.

### 6. Verify

```bash
Rscript envs/install_R_packages.R --check
```

This distinguishes "not installed" from "installed but will not load", the
latter being a missing system library rather than a missing R package, and
reports a GitHub package that is installed at another commit than the pinned
one. Then run the [demo](#demo), which runs the pipeline end to end on a
simulated dataset.

### Typical install time

On a normal desktop with a broadband connection:

| Step | Time |
|---|---|
| Clone | seconds |
| Nextflow + Java | 1-2 min |
| System libraries | 1-3 min |
| Python environment (conda + pip) | **2 min 06 s**, measured |
| R packages | **1-3 hours** |
| **Total** | **roughly 1.5-3.5 hours**, nearly all of it R |

The Python step is measured: 2 min 06 s on 4 cores, producing a 1.5 GB
environment, verified by importing every module the pipeline uses, generating
the demo dataset, and reading it back through the pipeline's own loader.

The R step dominates and varies enormously with what CRAN and Bioconductor
ship as binaries for your platform. On Linux, `BiocManager` builds most
packages from source, and Seurat, DESeq2 and their dependency trees are the slow
part. On macOS and Windows, binaries are usually available and the step takes
15 to 30 minutes. If you already have a Bioconductor 3.20 installation, it can
be minutes.

---

## Demo

A self-contained, fully simulated dataset lives in
[`examples/demo-dataset/`](examples/demo-dataset/). It exercises every stage of
the pipeline except the pathway analysis (the demo sets `skip_pathway = true`)
on one machine in minutes and needs no access to the manuscript data, which is
far too large to serve as a demo.

The inputs are committed to the repository (~830 KB), so they can be inspected
without running anything, and they are also reproducible from the generator at
a fixed seed.

### Instructions

```bash
conda activate bistro
bash examples/demo-dataset/run_demo.sh
```

That runs four steps: generate the simulated inputs, build the InSituType
reference, run BISTRO with `-profile full`, and verify the output against the
injected ground truth. It exits non-zero if any check fails. The demo config
enables the per-FOV quality-control signal diagnostic, and the spatial niche
identification runs with its default grid.

On an HPC cluster, submit it as a job rather than running it on a login node:

```bash
sbatch examples/demo-dataset/run_demo_slurm.sbatch
```

That variant layers
[`demo.cluster.config`](examples/demo-dataset/demo.cluster.config) on top of
`demo.config` to load environment modules per process, and runs the whole demo
inside a single allocation. Both files are written for the cluster of the
University of Bern (partition, module names and versions, a conda environment
named `py311`): on another cluster, adapt them first. They read two
environment variables, which have no default and are exported before `sbatch`:
`BISTRO_HPC_WORKSPACE`, the workspace whose `Workspace` module is loaded, and
`BISTRO_R_LIBS`, the R library that holds the BISTRO packages.

### Expected run time

| | |
|---|---|
| **Wall time** | **11 min 27 s to 20 min 43 s** (three runs) |
| Hardware | 4 cores of an AMD EPYC 7742, 8 GB allocated |
| Peak memory | 2.4 to 2.7 GiB |
| Nextflow tasks | 67 |
| Disk written | ~125 MB (inputs, run folder and work directory) |

Measured on Rocky Linux 9.7 with the versions listed above, with
`run_demo_slurm.sbatch`'s four steps (inputs, reference, pipeline,
verification) inside one allocation; the wall time varies with the load of the
shared file system. Peak memory stays well under the 8 GB allocated.

Both entry points run the same pipeline and the same verification, which
completes with 24 of 24 checks passing (last verified with
`run_demo_slurm.sbatch`).

### Expected output

Results land in `examples/demo-dataset/demo_output/`:

| Path | Contents |
|---|---|
| `BISTRO_report.html` | self-contained HTML report, ~2.3 MB |
| `decision_summary.csv` | the decision summary of the report as a table |
| `stages_computed.json` | which stage ran and which the configuration skipped |
| `norm/` | the 11 normalized count matrices |
| `hvg/` | per-method HVG tables and selections |
| `annotation/` | InSituType calls per normalization |
| `evaluation/batch_effect/` | per layer: response class and fit status, τ², FOV variance share, LRT, ΔBIC, drift statistics; the per-FOV signal tables |
| `evaluation/transformation/` | mean-variance slopes |
| `evaluation/hvg_benchmark/` | clustering stability, coherence, AUROC |
| `evaluation/annotation_agreement/` | pairwise ARI between normalizations |
| `evaluation/niche/` | BANKSY niches per normalization and setting, with their diagnostics |

The verification step prints a pass/fail line per check and ends with a
summary. A correct run reports **24 passed, 0 failed**:

```
  [CHECK] PASS  All 11 normalization layers produced
  [CHECK] PASS  Constant-sum layers (cp100, cp10k, cpm) are not fitted
  [CHECK] PASS  scTransform is modelled on its per-cell mean residual
            response_class pearson_residual, response_scale residual_mean, FOV variance share 0.0057
  [CHECK] PASS  BIC of the linear model counts the residual variance
            bic_no_fov minus the plain OLS BIC = 7.600902, log(n_cells) = 7.600902
  [CHECK] PASS  FOV batch effect is detected (LRT)
            lrt_pvalue = 0.000e+00 (injected var(u_fov) = 0.04580)
  [CHECK] PASS  tau^2 is within the sampling band implied by the FOV count
            REML 0.04084 vs injected 0.04580 (ratio 0.89)
  [CHECK] PASS  Acquisition drift recovered with the injected sign
            realised slope -0.02331/FOV, recovered -0.02129
  [CHECK] PASS  HVG selection is enriched for the planted markers
            26/40 markers in the top 0.25 (50 genes); p = 1.166e-09
  [CHECK] PASS  Intensity signal shares the FOV effect of library size
            simulated with 0.5 of the FOV offset: LRT p = 1.41e-51, cross-signal r = 0.981 (p = 2.70e-11)
  [CHECK] PASS  Annotation recovers the simulated cell types
            ARI = 1.000 over 2000 cells
  [CHECK] PASS  Niche step wrote every layer and setting
            11 layers x 9 settings, 99 partitions, 9 pairwise ARI matrices
  ...
  24 passed, 0 failed, 4 informational, 0 skipped
```

Exact numbers shift slightly with the threading of the linear algebra library
(BLAS) and with package versions; the checks are written to tolerate that.

### Why the ground truth matters

The simulation is not arbitrary. It plants a per-FOV library-size offset of
known variance, a systematic decline in that offset across the acquisition
order, 40 marker genes carrying the between-cell-type variance, and five cell
types, then records the realised values in `ground_truth.json`. A demo run is
therefore checked for **correctness**, not merely for completing.
[`examples/demo-dataset/README.md`](examples/demo-dataset/README.md) documents
each check and the statistical reasoning behind its pass criterion.

The demo also doubles as the executable specification of the input schema in
the next section.

---

## Input data

BISTRO starts from data that has **already been quality-controlled**. The
pipeline performs no cell or gene filtering of its own: whatever is in
`tables['filtered']` is what gets benchmarked. Producing that archive from a
vendor export is out of scope for this repository.

Every dataset needs three files (four with a GeoJSON annotation):

| File | Required | Purpose |
|---|---|---|
| `filtered.zarr` | yes | QC'd expression + cell metadata (schema below) |
| scRNA-seq (single-cell RNA sequencing) reference | if `skip_annotation = false` | InSituType cell-type calling |
| tissue annotation | yes | fixed effect in the batch-effect model |
| H&E (hematoxylin and eosin) alignment matrix | only with a GeoJSON annotation | maps H&E pixels to image pixels |

`examples/demo-dataset/make_demo_dataset.py` is a working, runnable
implementation of everything below. When this document and that script
disagree, the script is correct.

### 1. `filtered.zarr` schema

A [SpatialData](https://spatialdata.scverse.org) zarr archive. Only the table
is read; images, shapes and points are ignored (shape centroids are consulted
only as a last-resort fallback for coordinates).

**Structure**

| Element | Required | Notes |
|---|---|---|
| `tables['filtered']` | **yes** | the AnnData that the whole pipeline operates on |
| `tables['table']` | no | the raw table, before filtering. If present, it is re-indexed alongside `filtered` for MERSCOPE `EntityID` data, and its control features give the annotation the number of negative-control features of the panel (see [Negative controls and the InSituType background](#negative-controls-and-the-insitutype-background)) |

**`X`: the expression matrix**

* **Raw integer counts**, cells × genes. Dense or `scipy.sparse`; both are handled.
* **Must not be normalized or log-transformed.** Every method starts from these
  counts, and TMM, scran and DESeq2 estimate size factors that are only
  meaningful on raw counts.
* Negative-control probes should already be **removed** from `X`; their
  per-cell total is carried in `obs` instead (see `total_counts_Negative`).

**`var`: genes**

* `var_names` holds gene symbols and must be unique.
* Symbols must overlap the scRNA-seq reference's row names, or annotation
  produces no usable genes and the run stops.
* InSituType also needs at least 10 genes shared between a call and the
  reference profiles. A normalization whose HVG list at a given fraction
  shares fewer than 10 genes with the reference (for example 30 HVGs of a
  300-gene panel at the 10% fraction) is skipped with a warning and writes
  no annotation file; the other normalizations and fractions proceed, and
  the colormap and the agreement metrics use the annotations that exist.
* The R stages normalize `-`, `_`, `:`, `/` and spaces to `.`
  (`clean_gene_names()` in `bin/annotation/run_insitutype.R`, and the same
  substitutions in `bin/plotters/hvg_upset_plot.py`). Symbols free of those
  characters are safest.

**`obs`: the index**

Cell IDs, unique and stable. They are the join key between the expression
matrix, the enriched metadata, the tissue annotation and every annotation
output, so they must survive a CSV round-trip unchanged. If an `EntityID`
column is present (the MERSCOPE convention) it is promoted to the index
automatically.

**`obs`: required columns**

All coordinates are in **micrometers**; there is no unit conversion anywhere in
the pipeline.

| Column | Type | Used by |
|---|---|---|
| `x_local_um`, `y_local_um` | float | pseudo-FOV rasterization; SpaNorm coordinates on Xenium/MERSCOPE |
| `x_global_um`, `y_global_um` | float | SpaNorm coordinates on CosMx; GeoJSON point-in-polygon; spatial plots |
| `area_um2` | float | `areaNorm` size factors. This method has no toggle, so the column is always required |

**`obs`: conditionally required**

| Column | When | Notes |
|---|---|---|
| `total_counts_Negative` | `skip_annotation = false` | **Sum** of the negative-control counts per cell. `run_insitutype.R` divides it by the panel's number of negative-control features (`negative_features`) to get the per-cell mean InSituType expects. |
| `fov` | platforms with native FOVs (CosMx) | Integer FOV index. If absent, or constant, `assignFOV` rasterizes pseudo-FOVs from `x_local_um` / `y_local_um` using the technology's tile size. |
| `fov_center_x_um`, `fov_center_y_um` | never supplied by hand | Computed by `assignFOV` when missing. |

Any other columns are carried through to the metadata CSV untouched.

> **FOV numbering is the acquisition order.** The drift analysis regresses the
> per-FOV random intercepts against the FOV index, so for native-FOV platforms
> `fov` should increase in the order the instrument imaged the tiles.
> Rasterized platforms get a row-primary `fov` plus a column-primary `fov_perp`
> so the two scan directions can be compared. Where a drift is detected, keep
> the FOV identity as a covariate in your downstream models.
> The per-FOV quality-control signal diagnostic exists in the full configuration
> only (`-profile full`) and is off unless `fovSignals.enabled = true` is set:
> BISTRO then also reports, beside the drift test on raw counts, whether the
> per-FOV quality-control signals (negative and system probes, intensity, cell
> area, cell density, transcript assignment) drift with the FOV index and share
> the FOV effect of library size
> (`evaluation/batch_effect/<datasetName>_signal_drift_summary.csv`), which
> tells you whether the drift is confined to the RNA signal on that slide. The
> lightweight configuration (`-profile diagnose`) never runs it.

### 2. scRNA-seq reference

Two accepted forms, selected by file extension:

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
expressed genes the two statistics are not reliable, so a log-looking
reference gives a warning instead of stopping the run.

### 3. Tissue annotation

Required: the batch-effect model's fixed effect is
`log_LS ~ C(tissue_annotations)`, so there is no path through
`bin/evaluation/batch_effect.py` without it.

| Format | Requirements |
|---|---|
| `.csv` | a `tissue_annotations` column (`niche` and `banksy_0.8` are accepted and renamed), keyed by a `cell_ID` column or by the unnamed index column, matching `obs` index values |
| `.geojson` | a QuPath export whose `classification.name` gives the region label; assigned by point-in-polygon against `x_global_um` / `y_global_um` |

The same annotation anchors the spatial niche step: the enrichment of the
niches within the regions and the NMI between niche and FOV within regions are
computed against it. When the region labels are themselves computational
(clusters derived from the expression data, or labels computed by the vendor),
set `regions_are_computational = true`: the two diagnostics are then not
computed, since agreement with such labels is not agreement with an
independent observation of the tissue.

### 4. H&E alignment matrix

Only used with a GeoJSON annotation: a 3×3 affine as a headerless CSV, applied
to the polygons before they are scaled from image pixels to micrometers by
`pixelSize`.

---

## Configuration

Each dataset is described by one `.config` file in `sample_configs/`.
Use one of those as a template. The required parameters are:

```groovy
params {
    // ── Input data ──────────────────────────────────────────────────────
    zarrFile          = '/path/to/dataset_filtered.zarr'
    scReferenceFile   = '/path/to/scRNAseq_reference.RData'
    tissueAnnotation  = '/path/to/annotations.geojson'    // or .csv, or ''
    heAlignmentPath   = '/path/to/he_imagealignment.csv'  // Xenium only, or ''
    fovOrderPath      = ''                                // optional CSV (columns fov, order): the drift is tested along the rank of this order instead of the rank of the FOV identifier
    pixelSize         = 0.2125                            // µm per pixel

    // ── Dataset metadata ────────────────────────────────────────────────
    datasetName  = 'MyDataset'
    technology   = 'Xenium'        // 'CosMx' | 'Xenium' | 'MERSCOPE'

    // ── Negative controls (annotation) ──────────────────────────────────
    // Negative-control features of the panel (probes or blank barcodes)
    // summed into total_counts_Negative. Optional when the store keeps its
    // raw table, which is then counted; the two must agree.
    negative_features = 20
    // allow_no_background = true  // only for a dataset without negative-control counts

    // ── Platform-specific flags ─────────────────────────────────────────
    separate_fovs = '1'            // SpaNorm per-FOV ('1') or global ('0')
    add_global    = '0'

    // ── FOV assignment (optional, see "FOV assignment" below) ───────────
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
    // hvg_fractions). 1.0 is added automatically when the HVG benchmark runs
    // without a referenceAnnotation. The profiles set it; a value here
    // overrides them, so leave it commented when you use them.
    // annotation_fractions = 'threshold'

    n_boot_ci            = 200     // bootstrap draws for the intervals of τ² and of the
                                   // FOV variance share (0 = preview, no intervals)

    // ── Per-FOV quality-control signal diagnostic ────────────────────────
    // Off by default, and honoured under -profile full only (the full
    // configuration); diagnose never runs it. A config sets the keys it
    // changes; the values below are the defaults.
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
    // annotation CSV when skip_annotation = true and skip_hvg_bench = false.
    referenceAnnotation = ''

    // ── Toggles ─────────────────────────────────────────────────────────
    skip_annotation = false
    skip_pathway    = false
    // skip_hvg_bench = false      // set by the profiles (diagnose: true,
                                   // full: false); a value here overrides them
    skip_batch_effect = false      // true leaves the batch-effect evaluation
                                   // out of the run
    // skip_niche = false          // spatial niche identification; set by the
                                   // profiles (diagnose: true, full: false)
    restore_published = true       // skip a step if its outputs already exist
}
```

`hvg_fractions` drives the HVG selection (one table per layer and fraction)
and the UpSet plot; `annotation_fractions` says at which of those fractions
the cell-type annotation and the pathway analysis run. By default that is the
configured HVG threshold alone (`hvgThreshold`, 0.75 by default), which is the
only fraction the annotation agreement reads.

### FOV assignment

The process `assignFOV` gives every cell its field of view (FOV) identifier,
from the first of three sources that applies:

1. `fovMap`, a per-cell FOV map: a CSV with the columns `cell_id`, `fov` and,
   optionally, `fov_perp` and `fov_name`. It is meant for Xenium, which
   records the tile of each transcript (`fov_name`, analysis software 1.4
   onward) and no tile in the cell table.
   `bin/preprocessing/make_fov_map.py` builds the map from the vendor's
   transcript table: each cell gets the tile that holds most of its
   transcripts, and the tiles are numbered row by row over their labels
   (`fov`) and column by column (`fov_perp`):

   ```bash
   python bin/preprocessing/make_fov_map.py --transcripts transcripts.parquet --output fov_map
   ```

2. a `fov` column of `obs` with more than one value, the native FOVs of a
   platform that reports them per cell;
3. otherwise, pseudo-FOVs rasterized from `x_local_um` / `y_local_um` on a
   grid with the tile size of the technology (600 × 720 µm for Xenium,
   223 × 223 µm for MERSCOPE), numbered row by row (`fov`) and column by
   column (`fov_perp`). `fovTileUm = 'width,height'` sets another tile size.

Among the sample configurations, five Xenium ones set `fovMap` and two set
`fovTileUm`.

### FOV order file

`fovOrderPath` names an optional CSV with the columns `fov` and `order`, one
row per field of view (FOV). The FOV index of the drift test and of the
batch-effect tables is then the rank of each FOV in that order instead of the
rank of its identifier, and the intercepts table carries it in the column
`fov_index`. Every FOV of the run must be listed, and no two FOVs may share an
order. Two sample configurations use such a file,
`cosmx-normalPancreas-18k.config` and `cosmx-normalPrefrontalCortex.config`.
Their tables ship with the repository, in
[`sample_configs/fov_order/`](sample_configs/fov_order/), named after their
configuration; each holds the FOV identifiers of the slide and the order that
the data release of the slide gives them. The two configurations point at them
through `projectDir`, the folder that holds `run_BISTRO.nf`, so the path
resolves wherever the repository is cloned.

### Per-FOV quality-control signals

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
FOVs of that effect with the FOV effect of library size on raw counts.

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

### Spatial niches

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
package. Its resources are requested in `run_BISTRO.nf` (4 CPUs, 64 GB and
6 hours per layer). A generic `cpus`, `memory` or `time` setting of a config
does not replace them; a `withName: 'niche_identification'` selector in the
`process` block does. Eleven sample configurations request 8 CPUs per layer
in this way (see [The 22 configurations](#the-22-configurations)).

### Negative controls and the InSituType background

InSituType takes, for each cell, its **mean** negative-control count. BISTRO
computes it as `total_counts_Negative` divided by the number of
negative-control features of the panel (negative probes, or blank barcodes on
MERSCOPE), for example 10 on the CosMx 1,000-plex panel, 20 on the CosMx
6,000-plex and the Xenium 280- to 325-plex panels, 40 on the Xenium 5,000-plex
panel and 50 on the CosMx whole-transcriptome and MERSCOPE 500-plex panels.
InSituType does not use this mean as the cell's own background: it fits one
slope through the origin of the means on each cell's mean count over the genes
used and adds the fitted value to every gene, so a wrong number rescales the
background of every cell by the same factor.

* `negative_features` gives the number. When it is unset, BISTRO counts the
  negative-control features of the store's raw table (`tables['table']`):
  those flagged in the boolean `var` column `Negative`, or, without that
  column, those named `NegPrb*`, `Negative*`, `NegControlProbe*` or `Blank*`.
  When the config and the store both give a number they must agree, or the
  annotation stops.
* A dataset without negative-control counts (no `total_counts_Negative`
  column, or zero in every cell), or whose number of negative-control features
  is unknown, stops the annotation. Set `allow_no_background = true` to
  annotate it without a background term: InSituType then uses its floor
  (1e-5 per gene) for every cell.
* Each annotation task writes `annotation/<fraction>_HVG_insitutype_inputs.tsv`,
  one row per normalization: the genes used, the number of negative-control
  features and where it came from, the background mode and slope, and the
  reference with its scale statistics. `annotation/control_features.tsv` lists
  the control features found in the store.

The annotation uses no random numbers: the same inputs give the same labels.

### Reference annotation for the HVG benchmark

The marker-gene AUROC of the HVG benchmark (phase 4b in
`bin/evaluation/hvg_benchmark.py`) scores each normalization against a fixed
set of cell-type labels. By default those labels are the
InSituType calls for the `none` normalization at 100% HVG
(`annotation/1.0_HVG_none_annotation.csv`), which the pipeline produces itself.

Because that file only exists when the annotation step runs, the combination
`skip_annotation = true` + `skip_hvg_bench = false` requires an explicit
reference:

```groovy
referenceAnnotation = '/path/to/1.0_HVG_none_annotation.csv'
```

The file must have cell IDs in the index column and labels in a `sup.clust`
column (a single-column CSV also works). Setting it when the annotation step
*does* run overrides the derived reference, which is useful for scoring
against an external ground truth. If the combination is misconfigured, the
run aborts before any process is scheduled with a message naming the three
ways out.

### Configurations: the `diagnose` and `full` profiles

`nextflow.config` at the repository root defines two profiles, selected with
`-profile`:

| Profile | HVG benchmark | Spatial niches | Annotation and pathway analysis | Use |
|---|---|---|---|---|
| `diagnose` | skipped (`skip_hvg_bench = true`) | skipped (`skip_niche = true`) | at the configured HVG threshold only (`annotation_fractions = 'threshold'`, that is `hvgThreshold`, 0.75 by default) | the lightweight diagnostic configuration, the recommended entry point for a new dataset |
| `full` | run (`skip_hvg_bench = false`) | run (`skip_niche = false`) | at every fraction of `hvg_fractions` (`annotation_fractions = 'all'`) | the configuration of the 21 benchmark runs of the manuscript |

Both run every layer of `normalizations`, the batch-effect evaluation, the
transformation analysis, HVG selection at every fraction of `hvg_fractions`,
the annotation agreement and the report with its decision summary. The
per-FOV quality-control signal diagnostic is available under `full` only, and
runs there when the dataset config sets `fovSignals.enabled = true`.

```bash
nextflow run run_BISTRO.nf -c my_dataset.config -profile diagnose
nextflow run run_BISTRO.nf -c my_dataset.config -profile full
```

Number of Nextflow tasks of one run, with the eleven normalization layers and
the five HVG fractions of the sample configurations (the processes are those
of `run_BISTRO.nf`):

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
| Annotation agreement (`annotation_agreement`) | 1 | 1 |
| Report (`generate_report`) | 1 | 1 |
| **Total** | **108** | **33** |

The demo, with two HVG fractions and without the pathway step, comprises 67
tasks under `full`.

Without `-profile` the workflow defaults apply: the benchmark and the niche
identification run, the per-FOV signal diagnostic does not, and the
annotation is computed at the configured HVG threshold (`hvgThreshold`, 0.75
by default) and, because the benchmark takes it as its reference labels, at
`1.0`. This default is neither configuration: use `-profile full` for the
configuration of the benchmark runs of the manuscript and `-profile diagnose`
for a new dataset.

Precedence: a profile is applied when `nextflow.config` is read, before the
`-c` files, so a dataset config that sets `skip_hvg_bench`, `skip_niche` or
`annotation_fractions` itself overrides the profile. The 21 benchmark
configurations of `sample_configs/` set none of the three
(`annotation_fractions` is a commented line there), so the profile decides.
The in-house configuration, `TMA_1404.config`, sets `skip_hvg_bench = true`
and `skip_niche = true`: under `-profile full` it runs neither the HVG
benchmark nor the niche step. `annotation_fractions` takes the sentinels
`threshold` and `all` for the same reason: the profile cannot read the
`hvgThreshold` or `hvg_fractions` of a config applied after it, so
`run_BISTRO.nf` resolves them.
The report records which stages ran in `stages_computed.json` (see
[Outputs](#outputs)).

The `process { ... }` block at the bottom of the file controls resources and
`module load` commands; adjust for your cluster.

---

## Instructions for use

### Running BISTRO on your own data

**1. Prepare the inputs.** You need three files, described in full under
[Input data](#input-data):

- a quality-controlled `filtered.zarr`. BISTRO does no filtering of its own,
  so cell and gene QC must already be done
- an scRNA-seq reference (`.RData` holding `profile_matrix`, or a Seurat
  `.rds`), unless you set `skip_annotation = true`
- a tissue annotation (`.csv` or QuPath `.geojson`)

The single most common failure is a zarr that does not carry the required
`obs` columns. Check yours before launching a long run:

```python
import spatialdata as sd
obs = sd.SpatialData.read("my_filtered.zarr").tables["filtered"].obs
required = ["x_local_um", "y_local_um", "x_global_um", "y_global_um", "area_um2"]
print("missing:", [c for c in required if c not in obs.columns])
# plus 'total_counts_Negative' if you will run annotation (and set negative_features),
# and 'fov' for platforms with native FOVs
```

[`examples/demo-dataset/make_demo_dataset.py`](examples/demo-dataset/make_demo_dataset.py)
builds a schema-correct archive from scratch and is the reference to copy
from.

**2. Copy the closest sample config and edit the paths.** Start from the entry
in [`sample_configs/`](sample_configs/) matching your platform, since
`technology`, `pixelSize`, `separate_fovs` and `add_global` are already set
appropriately there:

```bash
cp sample_configs/xenium-cancerBreast-5k.config my_dataset.config
```

Then edit, at minimum: `zarrFile`, `scReferenceFile`, `tissueAnnotation`,
`datasetName`, `output_folder_path`, `workDir` and `color_list`. Every
parameter is documented in [Configuration](#configuration). Where the copied
configuration sets them, also remove or repoint `params.fovMap` (five Xenium
configurations, the one copied above among them; see
[FOV assignment](#fov-assignment)), `params.fovTileUm` (two Xenium
configurations) and `fovOrderPath` (two CosMx configurations, see
[FOV order file](#fov-order-file)): they belong to the slide of that
configuration.

Three things are specific to the cluster on which the manuscript runs were
made and have to be dealt with on any other system:

- **The `process { ... }` block at the bottom of the file, with the
  `executor { ... }` block after it.** It submits every task to Slurm
  (`executor = 'slurm'`) with a queue, a quality of service and an account of
  that cluster (`queue`, `clusterOptions`), and its `beforeScript` entries
  load environment modules, point `R_LIBS_USER` at an R library on that
  cluster and activate a conda environment named `py311`. Replace the whole
  block with the executor, the resources and the environment setup of your
  system. The selectors `withLabel: 'r_process'` and
  `withLabel: 'python_process'` are where the R and the Python environment of
  the tasks are prepared.
  [`examples/demo-dataset/demo.config`](examples/demo-dataset/demo.config)
  holds a block for a single machine (`executor = 'local'`, no `beforeScript`:
  the tasks use the R installation and the conda environment that are active
  when Nextflow is launched).
- **The pathway step.** The process `pathway_analysis_hvg` of `run_BISTRO.nf`
  runs `module load CMake` before its R script, so it needs a system with
  environment modules that provides a module of that name. On any other
  system set `skip_pathway = true`: `stages_computed.json` then records the
  pathway analysis as skipped, and the decision summary carries no pathway
  neutrality value.
- **`color_list`.** The parameter has no default and is needed whenever the
  annotation runs. It names a text file without header with one colour per
  line, and it must hold more lines than there are cell types in the
  annotation: `bin/plotters/create_colormap.R` gives each cell type the number
  of a line of its own. The sample configurations name a file that is not
  part of the repository;
  [`examples/demo-dataset/demo_color_list.txt`](examples/demo-dataset/demo_color_list.txt)
  (ten colours) serves for up to nine cell types.

**3. Size the resources.** The `process` block memory in the sample configs is
set for datasets of up to ~730,000 cells and ~9,700 genes after quality
control. For a smaller panel, reduce it; see the table under
[Hardware](#hardware).

**4. Run.** For a new dataset, start with the `diagnose` profile; `full`
adds the HVG benchmark and the spatial niche step, the configuration of the
benchmark runs of the manuscript:

```bash
nextflow run run_BISTRO.nf -c my_dataset.config -profile diagnose
```

On a cluster, add an executor and per-label environment setup. The pattern is
in [`examples/demo-dataset/demo.cluster.config`](examples/demo-dataset/demo.cluster.config),
which can be layered on with a second `-c` so the dataset config stays free of
site-specific settings:

```bash
nextflow run run_BISTRO.nf -c my_dataset.config -c my_cluster.config -profile diagnose
```

**5. Read the report.** `output_folder_path/BISTRO_report.html` is
self-contained and collects every figure and table; see
[Outputs](#outputs) for the directory layout.

### Reproducible bash launcher

A ready-to-edit launcher is in [`examples/run_bistro_local.sh`](examples/run_bistro_local.sh).
Copy it, edit the four paths at the top, and run:

```bash
cp examples/run_bistro_local.sh my_run.sh
# edit BISTRO_DIR, CONFIG_PATH, WORK_DIR, NXF_CACHE
bash my_run.sh
```

The launcher runs `-profile diagnose`; change it to `-profile full` for the
HVG benchmark and the spatial niche step. It starts each run in its own launch
directory with its own Nextflow home (`NXF_HOME`), so that the logs and the
lock files of several datasets do not collide, and it forwards exit codes so
it is safe to wrap in `cron`, `tmux`, or your own scheduler. It also exports
`NXF_WORK`, which sets the work directory only when the configuration does
not: a `workDir` in the configuration, as in every sample configuration, takes
precedence.

### Running the tests

The unit tests in [`tests/`](tests/) cover the batch-effect evaluation, the
per-FOV signal diagnostic, the niche identification and the decision summary.
They run in process on synthetic data, without network access, and need
`pytest` in the BISTRO Python environment. pytest is a test dependency and is
not in `envs/requirements-lock.txt`, so the install steps above do not provide
it: add it with `pip install pytest`. The environment of the manuscript holds
pytest 9.0.2, recorded in `envs/python_packages.csv`. From the repository
root:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m pytest -q tests
```

Set the three thread variables in the shell, as above. The fits of the tests
are small, and without the limit every linear-algebra call opens one thread
per core, which makes the suite many times slower on a machine with many
cores. With one thread the suite of 77 tests takes one to two minutes.

### Common problems

| Symptom | Cause |
|---|---|
| `Unknown technology: ...` | `technology` must be exactly `CosMx`, `Xenium` or `MERSCOPE` |
| R package "not found" that is definitely installed | a missing system library, not a missing package. Run `Rscript envs/install_R_packages.R --check` |
| `Importing the numpy C-extensions failed` | `PYTHONPATH` from environment modules is shadowing the conda env; clear it (`env -u PYTHONPATH ...`) |
| Annotation stops with `no negative-control counts` | `total_counts_Negative` is missing or zero in every cell, or the number of negative-control features is unknown: add the column, set `negative_features`, or set `allow_no_background = true` to annotate without a background term (or `skip_annotation = true`) |
| Annotation stops with `negative_features = N, but the store lists M negative-control features` | the config and the store's raw table disagree: correct `negative_features`, or check which features were summed into `total_counts_Negative` |
| `module load CMake` not found | only the pathway step does this; set `skip_pathway = true` off-cluster |
| `WARN: params.normalizations: '...' is not implemented and is skipped` | a layer name that BISTRO does not know; the warning lists the available names, and the run goes on without that layer |
| `-profile diagnose` still runs the HVG benchmark | the dataset config sets `skip_hvg_bench` itself, which overrides the profile; comment the line out |
| `-profile full` runs neither the HVG benchmark nor the niche step | the dataset config sets `skip_hvg_bench = true` or `skip_niche = true` itself (as `sample_configs/TMA_1404.config` does), which overrides the profile; comment the lines out |

---

## Outputs

All outputs are written to `params.output_folder_path` and mirror the
sub-directory names declared in the config:

```
<output_folder_path>/
├── norm/                                # one CSV per normalization (cells × genes)
│   ├── *_counts.csv, *_metadata.csv     # raw matrix + FOV-enriched metadata
│   ├── *_areaNorm.csv, *_cpm.csv, …     # 11 normalization layers
│   └── *_areaSF.csv, *_cpmSF.csv, …     # size factors (where applicable)
├── hvg/                                 # per-layer HVG tables + top-fraction selections
├── annotation/                          # InSituType cell-type calls per HVG fraction, with the inputs of each call
├── pathway/                             # GO (Gene Ontology) / MSigDB enrichments on HVGs
├── plots/                               # UpSet, pathway, GSVA, spatial plots
└── evaluation/
    ├── batch_effect/                    # per-layer summary (class, status, OLS + MELM), random intercepts, FOV summary
    │   ├── *_fov_signals.csv            # only with fovSignals.enabled = true under -profile full:
    │   ├── *_signal_drift_summary.csv   #   per-FOV signal table, one row per signal (FOV effect, drift,
    │   └── *_signal_intercepts.csv      #   correlation with library size), per-FOV series of each signal
    ├── transformation/                  # mean-variance, PC1 (first principal component) correlation, transform summary
    ├── hvg_benchmark/                   # per-layer × per-fraction clustering / coherence / AUROC
    ├── annotation_agreement/            # pairwise ARI between normalizations
    └── niche/                           # per layer and setting: niche labels, enrichment and count tables;
                                         #   per layer: summary, stability, seed replicates, FOV table, timing;
                                         #   pairwise ARI between layers per setting, mean ARI, cell regions
├── decision_summary.csv                 # decision layer: the decision summary as a table
├── stages_computed.json                 # decision layer: which stage ran and which the configuration skipped
└── BISTRO_report.html                   # decision layer: all diagnostics for this dataset in one self-contained report
```

### The batch-effect summary

`evaluation/batch_effect/<datasetName>_batch_effect_summary.csv` has one row per
normalization layer. Before any model is fitted, each layer is assigned to a
class from its per-cell row sums (`response_class`), and `fit_status` says what
happened to it:

| `response_class` | Layers | What is modelled | What is reported |
|---|---|---|---|
| `library_size` | raw counts, areaNorm, DESeq2, TMM, SpaNorm-logpac; scran while its size factors are computed (up to 50,000 cells) | log(1 + row sum) | τ² with its bootstrap interval, the FOV variance share (`icc_reml`), LRT, ΔBIC, drift of the FOV random intercepts on the FOV index, end-to-end bias shift (`bias_shift_pct`) |
| `pearson_residual` | scTransform, SpaNorm-pearson | per-cell mean residual, every residual bounded at ±√(N/30) | LRT, ΔBIC, the FOV variance share with its interval, drift correlation; no relative bias and no bias shift |
| `constant_sum` | CP100, CP10K, CPM; scran above 50,000 cells | nothing: every cell has the same total, so the FOV models are not defined | `fit_status = not_applicable_constant_library_size`, every statistic empty |

`fit_status` is `fitted`, `fitted_not_converged`,
`not_applicable_constant_library_size` or `failed: <ErrorType>: <message>`; a
layer that fails keeps its row. The HTML report and the band column of
`decision_summary.csv` print the constant-sum status as "no variability between
FOVs (constant library size)". The LRT of the FOV variance is referenced to the
boundary mixture ½χ²₀ + ½χ²₁ (`lrt_reference`; p = 1 when the statistic is
zero), ΔBIC counts the residual variance in both models (ΔBIC = LRT statistic −
log N), and the intervals come from a cluster bootstrap that resamples FOVs
(`n_boot_ci` draws; 0 skips it). The model pickle is light by default (parameter
tables, variance components, log-likelihoods, intercepts and bootstrap draws);
`--save_models full` of `bin/evaluation/batch_effect.py` keeps the statsmodels
objects, and `--diagnostic_fov_ols` adds the linear model with one dummy per FOV
(`aic_with_fov`, `bic_with_fov`), whose design matrix is large.

The report and the decision summary are written for every configuration,
including runs with `skip_annotation = true`, `skip_hvg_bench = true` or
`skip_batch_effect = true`. A section whose stage the run skipped is marked as
not computed, with the reason, and no file of that stage is read, even when an
earlier configuration left some in the run folder; `stages_computed.json`
records the configuration the workflow resolved (skip flags, normalization
layers, HVG and annotation fractions), the status of every stage, of every
report section and of every decision block.

### Decision summary

The report opens with a decision summary, the output of the decision layer:
the recommendation bands of Supplementary Table 1 of the manuscript applied to
the diagnostics of this dataset, each positioned against the same quantity on
the benchmark slides. It has seven blocks: field of view (FOV) drift, with its
band and recommended action; residual FOV effect by normalization; variance
stabilization; normalization by analytical goal; highly variable gene (HVG)
threshold; a caveat on annotation agreement; and the spatial niches, ranked
per normalization by each niche diagnostic at one setting of the grid, without
an action band. A block whose inputs the run
did not write (for example the HVG benchmark under `skip_hvg_bench = true`) is
reported as not computed, with the reason, and that status agrees with
`stages_computed.json`. Block 1 also lists the per-FOV quality-control signals
when the run computed them (the full configuration with
`fovSignals.enabled = true`: drift r, adjusted p and the correlation of their
FOV effect with that of library size), as descriptive evidence without a band,
since the benchmark reference carries no distribution for them. The same rows
are written to
`decision_summary.csv` beside the report, with the columns `block`,
`quantity`, `dataset_value`, `benchmark_median`, `benchmark_min`,
`benchmark_max`, `percentile_rank`, `band`, `evidence_class`, `recommendation`
and `reference_version`.

The benchmark values come from `reference/benchmark_reference_<date>.csv`,
built by the [BISTRO-benchmark](https://github.com/digitalpathologybern/BISTRO-benchmark) repository from the benchmark runs and shipped
here with a sidecar `.json` that records the pipeline commits, the cohort and
the status of the table. The current table,
`reference/benchmark_reference_2026-12-01.csv`, holds the 21 benchmark slides
of the 2026-11-11 cohort; its spatial niche rows (block 7) cover all 21
slides, and the rows computed against region annotations (the enrichment of
the niches within the regions and the NMI between niche and FOV within
regions) cover the seven Xenium slides with pathologist regions. The dataset
under analysis is left out of
its own benchmark values when it is one of the benchmark slides. Set
`params.benchmarkReference` in the config to use another table. The Supplementary Table 1 constants are in
`bin/report/decision_bands.json`. Each row states what its diagnostic measures
(column `evidence_class`): `statistical`, a property of the data
representation itself, before any clustering or annotation (FOV drift,
residual FOV effect, variance stabilization); `internal`, the internal
consistency of a pipeline or the agreement between pipelines, measured without
any independent observation of the tissue (normalization by goal, HVG
threshold, annotation agreement, and the continuity, agreement and FOV rows of
the spatial niches); `external`, agreement with an independent observation of
the same tissue supplied by the user (the enrichment rows of the spatial
niches). External validity, agreement with an independent observation of the
same tissue, is computed only for the spatial niches and only where the user
supplies region annotations that are not themselves computational (block 7);
no other block computes it.

---

## Resuming / caching

The pipeline caches as:

**`restore_published = true`** (default): each process checks
   `params.output_folder_path/<step>/` *before* running and short-circuits via
   symlinks if the expected output already exists. Set `restore_published =
   false` in the config to force a clean recomputation.

To rerun a single step from scratch, delete its sub-directory under the output
folder.

The batch-effect step keeps per-layer checkpoints inside its published folder
(`evaluation/batch_effect/checkpoints/`: one summary, one intercepts table and one
model pickle per layer) and reuses a checkpoint whose `code_version` matches the
running code. To recompute the step on new code, move the published
`evaluation/batch_effect/` folder aside (checkpoints included) and set
`restore_published = false`; otherwise the process restores the published files by
symlink and, if only the checkpoints remain, reuses them.

---

## Reproducing the manuscript results

Every per-slide result in the manuscript comes from this pipeline, run once
per dataset with the config committed here and `-profile full`. Such a run
executes every stage, the batch-effect evaluation and the spatial niche step
included; the in-house configuration leaves out the HVG benchmark and the
niche step (see [The 22 configurations](#the-22-configurations)). The
cross-dataset tables, the reference table of the decision summary and the
data panels of the figures are built from the run folders by
[BISTRO-benchmark](https://github.com/digitalpathologybern/BISTRO-benchmark).

> **Data availability.** The processed `filtered.zarr` archives, scRNA-seq
> references and tissue annotations are deposited at
> **[GEO accession, to be added on submission]**. The paths in
> `sample_configs/` point at the internal locations used during development;
> repoint `zarrFile`, `scReferenceFile`, `tissueAnnotation`,
> `output_folder_path` and `workDir` at your copy of the deposited data.

### Random seeds

Every stochastic step that changes a result has a fixed seed:

| Step | Script | Seed |
|---|---|---|
| SpaNorm | `bin/normalization/spanorm.R` | `set.seed(0)` |
| scran (the subsample of up to 50,000 cells for the size factors) | `bin/normalization/scran_norm.R` | `set.seed(42)` |
| scTransform (its subsample of 5,000 cells) | `bin/normalization/scTransform_norm.R` | the `seed.use` default of Seurat's `SCTransform`, 1448145 |
| Bootstrap interval of the FOV variance | `bin/evaluation/batch_effect.py`, `utils/helpers.py` | 42; draw b uses 42 + b |
| Subsample of 50,000 cells of the batch-effect cell overview | `bin/evaluation/batch_effect.py` | 42 |
| HVG benchmark (principal component analysis (PCA), neighbours, Leiden, bootstraps, random gene sets, repeats) | `bin/evaluation/hvg_benchmark.py` | `hvg_seed` (42 in every config); bootstrap b uses `hvg_seed` + b, the random gene sets `hvg_seed` + 9999, repeat r `hvg_seed` + r |
| Spatial niches (PCA, Leiden) | `bin/evaluation/niche_identification.py` | `niche_seed` (1234); replicate i uses `niche_seed` + i |
| Subsamples and jitter of the report | `bin/report/generate_report.py`, `utils/helpers.py` | 0 |
| Demo dataset | `examples/demo-dataset/make_demo_dataset.py` | 42; the per-FOV signal columns 43 |

The cell-type annotation (`insitutypeML`, supervised) draws no random numbers.
The colours of the cell types (`bin/plotters/create_colormap.R`) are drawn
without a seed; they change the plots, not a result. The GSVA plot, disabled by
default, sets `set.seed(123)`.

### The 22 configurations

| Config | `datasetName` | Platform | Panel | Tissue |
|---|---|---|---|---|
| `cosmx-crc-18k-11.config` | CosMx-ColonCancer-11-18k | CosMx | 18k | Colon |
| `cosmx-crc-18k-12.config` | CosMx-ColonCancer-12-18k | CosMx | 18k | Colon |
| `cosmx-crc-18k-21.config` | CosMx-ColonCancer-21-18k | CosMx | 18k | Colon |
| `cosmx-crc-18k-22.config` | CosMx-ColonCancer-22-18k | CosMx | 18k | Colon |
| `cosmx-crc-18k-23.config` | CosMx-ColonCancer-23-18k | CosMx | 18k | Colon |
| `cosmx-crc-18k-24.config` | CosMx-ColonCancer-24-18k | CosMx | 18k | Colon |
| `cosmx-cancerLiver-1k.config` | CosMx-LiverCancer-1k | CosMx | 1k | Liver (cancer) |
| `cosmx-normalLiver-1k.config` | CosMx-NormalLiver-1k | CosMx | 1k | Liver (normal) |
| `cosmx-normalPancreas-18k.config` | CosMx-Pancreas-18k | CosMx | 18k | Pancreas |
| `cosmx-normalPrefrontalCortex.config` | CosMx-PrefrontallCortex-6k | CosMx | 6k | Prefrontal cortex |
| `TMA_1404.config` | TMA1404 | CosMx | 1k | Colorectal cancer liver-metastasis TMA |
| `merscope-brain-1k.config` | MERSCOPE-Brain-1k | MERSCOPE | 1k | Brain |
| `merscope-coloncancer-500-p1.config` | MERSCOPE-ColonCancer-P1-500 | MERSCOPE | 500 | Colon |
| `merscope-livercancer-500-p1.config` | MERSCOPE-LiverCancer-P1-500 | MERSCOPE | 500 | Liver |
| `merscope-lungcancer-500-p1.config` | MERSCOPE-LungCancer-P1-500 | MERSCOPE | 500 | Lung |
| `xenium-cancerBreast-5k.config` | Xenium-CancerBreast-5k | Xenium | 5k | Breast |
| `xenium-cancerBreastS1R1.config` | Xenium-CancerBreast-S1R1-300 | Xenium | 300 | Breast |
| `xenium-cancerBreastS1R2.config` | Xenium-CancerBreast-S1R2-300 | Xenium | 300 | Breast |
| `xenium-cancerBreastS2.config` | Xenium-CancerBreast-S2-300 | Xenium | 300 | Breast |
| `xenium-normalColon-300.config` | Xenium-HealthyColon-300 | Xenium | 300 | Colon |
| `xenium-cancerOvarian-5k.config` | Xenium-CancerOvarian-5k | Xenium | 5k | Ovary |
| `xenium-cancerCervical-5k.config` | Xenium-CancerCervical-5k | Xenium | 5k | Cervix |

`hvgThreshold = '0.75'` throughout. CosMx datasets use
`separate_fovs = '1'` and `add_global = '1'`; MERSCOPE and Xenium use `'0'`
and `'0'`. Five configs deviate deliberately:

- **`xenium-cancerBreast-5k.config`, `xenium-cancerOvarian-5k.config`,
  `xenium-cancerCervical-5k.config`**: `separate_fovs = '1'` with
  `add_global = '0'`, the only Xenium datasets run per-FOV, because of the
  5,000-plex panel size.
- **`TMA_1404.config`**, the in-house configuration: the only one with
  `skip_hvg_bench = true` and `skip_niche = true`, so that under
  `-profile full` it runs neither the HVG benchmark nor the niche step; and
  the only one with `vc_column = 'patient'`, since a tissue microarray (TMA)
  carries multiple patients per slide, and with
  `fixed_effect_column = 'location'`.
- **`cosmx-cancerLiver-1k.config`**: the only one setting
  `restore_published = true` explicitly.

The resource requests are set per configuration in its `process` block. Each
requests 2 CPUs, 256 or 512 GB and 23 hours by default, and 6 CPUs and 768 GB
for scran and the two SpaNorm layers; the HVG benchmark requests 2 or 4 CPUs
and 128 to 320 GB per task. For the spatial niche step, the configurations of
the eleven largest slides (392,862 cells or more) request 8 CPUs per layer
task: the six `cosmx-crc-18k-*` configurations, `cosmx-cancerLiver-1k`,
`merscope-coloncancer-500-p1`, `merscope-livercancer-500-p1`,
`xenium-cancerBreast-5k` and `xenium-cancerCervical-5k`. The other
configurations keep the 4 CPUs of the process. `cosmx-crc-18k-11.config` also
requests 96 GB per layer task of the niche step, where the process requests
64 GB.

### scRNA-seq references

| Reference | Used by |
|---|---|
| `ColonCRC.RData` | the six CosMx colon datasets, MERSCOPE-ColonCancer, Xenium-HealthyColon |
| `BreastCancer_Wu.RData` | all four Xenium breast datasets |
| `HCC_reference.RData` | CosMx-LiverCancer-1k, MERSCOPE-LiverCancer |
| `Brain_AllenBrainAtlas.RData` | CosMx-PrefrontalCortex, MERSCOPE-Brain |
| `Liver_HCA.RData` | CosMx-NormalLiver-1k |
| `Pancreas_HCA.RData` | CosMx-Pancreas-18k |
| `LungCancer.RData` | MERSCOPE-LungCancer |
| `OvarianCancer.RData` | Xenium-CancerOvarian-5k |
| `CervicalCancer.RData` | Xenium-CancerCervical-5k |
| `LiuX_CRC_LiverMet_Reference_Profile.RData` | TMA1404 |

### Running them

One invocation per dataset. The 21 benchmark configurations are run with
`-profile full`: HVG benchmark and niche step on, annotation at every
fraction. The in-house configuration is launched with the same command; its
own `skip_hvg_bench = true` and `skip_niche = true` switch the two steps off.

```bash
for cfg in sample_configs/*.config; do
    nextflow run run_BISTRO.nf -c "$cfg" -profile full
done
```

In practice these were submitted individually, because a single 18k-plex dataset
needs up to 768 GB for the scran and SpaNorm steps and produces 100 to 400 GB of
intermediate matrices, so running all 22 concurrently is not realistic. The 21
benchmark runs finished in 11 to 52 hours of elapsed time each (median 16
hours), with their tasks in parallel on a cluster: budget half a day to about
two days per dataset.

### Launch settings

A sample configuration holds the dataset parameters and the resource requests
of a run. The runs of the manuscript were launched with `-profile full` and
with a few further settings, which say where a run writes and how its jobs are
submitted to the scheduler. They were passed as additional `-c` files after
the sample configuration; those files are not part of this repository. The
output folder and the work directory of every run were redirected
(`output_folder_path`, `workDir`). `restore_published = false` kept every step
from being restored from files in the output folder.
`executor.queueSize = 64` let up to 64 tasks of a run wait or run in the
scheduler at the same time (the sample configurations hold 25). A job
submission that the scheduler refused was retried
(`executor.retry.maxAttempts = 15`, `executor.retry.maxDelay = '3 min'` and an
`executor.submit.retry.reason` pattern for time-outs and input/output errors
of the scheduler), and the submitted jobs carried a common name prefix.
For every process of a run, the first attempt requested memory and time sized
from the scheduler accounting of an earlier run of the same dataset; a retried
task requested the memory of the sample configuration, or more where that
earlier run had ended within 20 percent of its limit, and 23 hours. The
exception is the HVG benchmark of `cosmx-crc-18k-11`, whose tasks requested
256 GB on every attempt, where the sample configuration requests 320 GB. None
of these settings changes what a run computes: a run of a benchmark
configuration with `-profile full` executes every stage, the batch-effect
stage and the niche step included (108 tasks, see
[Configurations](#configurations-the-diagnose-and-full-profiles)).

### Where each result comes from

| Analysis of the manuscript | Output of a run |
|---|---|
| FOV batch effect (τ², LRT, drift) | `evaluation/batch_effect/<datasetName>_batch_effect_summary.csv` |
| Transformation / mean-variance | `evaluation/transformation/<datasetName>_transformation_summary.csv` |
| HVG selection benchmark | `evaluation/hvg_benchmark/` |
| Annotation agreement | `evaluation/annotation_agreement/<datasetName>_pairwise_ari_0.75.csv` |
| Spatial niches | `evaluation/niche/` |
| Diagnostic figures of one dataset | `BISTRO_report.html`, plus the per-step `plots/` directory |

The cross-dataset panels of the manuscript aggregate the per-dataset tables
above over the 21 benchmark slides; the scripts that draw them are in
BISTRO-benchmark.

---

## License

Released under the MIT License. See [`LICENSE`](LICENSE).

BISTRO orchestrates third-party normalization methods that carry their own
licenses (among them edgeR, DESeq2, scran, SpaNorm, Seurat/SCTransform and
InSituType). Each is invoked as a separate process rather than linked, but if
you redistribute BISTRO together with those dependencies, check their terms.

---
