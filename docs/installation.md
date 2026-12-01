# Installation details

The installation steps are in the [README](../README.md#installation). This
page gives the tested versions, the packages, the system libraries and the
notes for clusters with environment modules.

Short names: OS, operating system; DSL2, the second version of the Nextflow
language; API, application programming interface; CRAN, the Comprehensive R
Archive Network; GPU, graphics processing unit; HPC, high-performance
computing; WSL2, Windows Subsystem for Linux; GSVA, gene set variation
analysis; MSigDB, Molecular Signatures Database; TMM, trimmed mean of
M-values; GLPK, GNU Linear Programming Kit; ICU, International Components for
Unicode; GDAL, Geospatial Data Abstraction Library; UDUNITS, a library of units
of physical quantities.

## Operating system

BISTRO is a Nextflow pipeline and has no OS-specific code, but it has only
been tested on Linux.

| | |
|---|---|
| **Tested on** | Rocky Linux 9.7 (Blue Onyx), kernel 5.14.0, x86_64 |
| Expected to work | Any x86_64 Linux with the dependencies below; macOS (Intel or Apple silicon), untested |
| Windows | Not supported directly. Use WSL2 with a Linux distribution, untested |

## Core software

| Component | Minimum | Tested with |
|---|---|---|
| Nextflow | 23.04 (DSL2); newer than 24.04 untested | 24.04.4 |
| Java | 11 | 11.0.20 and 17.0.6 |
| conda | any recent conda or Mamba | 23.7.4 |
| Python | 3.11 | 3.11.8 |
| R | 4.4 | 4.4.2 |
| Bioconductor | 3.20 | 3.20 |

## Python packages

[`envs/requirements-lock.txt`](../envs/requirements-lock.txt) pins the 112
packages that pip installs, transitive dependencies included; the conda step
of the installation provides Python, setuptools, numpy, packaging and the Java
(openjdk) that Nextflow needs.
[`envs/environment.yml`](../envs/environment.yml) is a readable summary of the
~20 packages BISTRO imports directly, not an install file.
[`envs/python_packages.csv`](../envs/python_packages.csv) records all 447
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

**Why `--no-deps`.** The manuscript environment holds pandas 2.0.0 together
with xarray 2024.11.0, which declares `pandas>=2.1`. The combination runs
correctly, because the spatialdata code paths that BISTRO uses do not touch
the pandas 2.1 API, but pip's resolver does not build it. The install
therefore bypasses the resolver with `--no-deps`, which installs exactly the
lines of the lock file: that is why the file lists every transitive
dependency, and why it is regenerated with `pip freeze` rather than edited by
hand.

## R packages

[`envs/R_packages_installed.csv`](../envs/R_packages_installed.csv) lists the
345 packages R loads in the manuscript environment, with version, source (base
R, CRAN, Bioconductor or GitHub) and, for the three packages installed from
GitHub, the commit. [`envs/R_packages.csv`](../envs/R_packages.csv) records
all 371 installations of that environment (26 packages are present both in the
R module and in the user library); it is a provenance record. The packages
that matter most:

| Package | Version | Role |
|---|---|---|
| SpaNorm | 1.0.0 | spatially aware normalization |
| InSituType | 2.0, commit `f3ef0dd` | cell-type annotation |
| scran | 1.34.0 | pooling-based size factors |
| DESeq2 | 1.46.0 | median-of-ratios size factors |
| edgeR | 4.4.2 | TMM size factors |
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
2026.1 archive into the R cache directory of the user
(`tools::R_user_dir("msigdbr", "cache")`), so the pathway step needs network
access once per user account.

The two installers:

- `Rscript envs/install_R_packages.R` installs the direct dependencies of the
  pipeline from CRAN and Bioconductor at their current versions, and InSituType
  from GitHub at the commit of the manuscript; CRAN and Bioconductor resolve
  the transitive dependencies. `--optional` adds scGSVA, also at its recorded
  commit, which only the GSVA step needs (its call is commented out in
  `run_BISTRO.nf`). `--check` reports what is missing, what does not load and a
  GitHub package installed at another commit than the pinned one.
- `Rscript envs/install_R_packages_pinned.R` installs the versions of the
  manuscript environment (R 4.4.2, Bioconductor 3.20) from
  `envs/R_packages_installed.csv`: CRAN packages at the listed version,
  Bioconductor packages through the release (3.20; GO.db is recorded at
  release 3.18), and the three GitHub packages (InSituType, scGSVA, peakRAM) at
  the listed commit. `--check` only reports what is missing, at another
  version or at another commit.

## System libraries

Several R packages link against C/C++ libraries that must be present at
**load** time, not only at install time. When one is missing, the R package
installs and then fails to load, which is easy to misread as a missing
package.

| Library | Needed by | Debian/Ubuntu | Symptom if absent |
|---|---|---|---|
| GLPK | igraph → Seurat, scran | `libglpk-dev` | `libglpk.so.40: cannot open shared object file` |
| ImageMagick (Magick++) | magick → SpatialExperiment | `libmagick++-dev` | `libMagick++-7...: cannot open shared object file` |
| libxml2 | XML, xml2 | `libxml2-dev` | fails at install |
| libcurl | curl → msigdbr, magick | `libcurl4-openssl-dev` | fails at install |
| OpenSSL | openssl → httr → Seurat | `libssl-dev` | fails at install |
| ICU | stringi | `libicu-dev` | `libicui18n.so...: cannot open shared object file`. Optional at install: without it stringi builds its bundled ICU |

`Rscript envs/install_R_packages.R --check` tells "not installed" from
"installed but not loadable".

On an HPC cluster with environment modules these libraries are usually
modules that are not loaded;
[`examples/demo-dataset/demo.cluster.config`](../examples/demo-dataset/demo.cluster.config)
holds the set used on the cluster of the manuscript runs. The configurations
in [`sample_configs/`](../sample_configs/) also load a GDAL and a UDUNITS
module. No R package of the manifest links against these two libraries; on
that cluster the ICU and ImageMagick modules replace the ICU version R links
against, and the GDAL module loaded after them restores it, without which R
does not start.

## Hardware

No non-standard hardware is required: there is no GPU code path and no
dependency on an accelerator, interconnect or specialised storage. Memory is
the binding constraint, and it grows with cells × genes:

| Workload | Cores | Memory | Disk |
|---|---|---|---|
| **Demo** (2,000 cells × 200 genes) | 2 to 4 | **8 GB** is ample; measured peak 2.4 to 2.7 GiB | ~130 MB |
| Small panel (~10⁵ cells × 300 to 1,000 genes) | 4 to 8 | 32 to 64 GB | ~50 GB |
| Manuscript datasets (up to ~730,000 cells and ~9,700 genes after quality control) | 8 or more; a task requests 1 to 8 | **256 or 512 GB** for most steps, and **768 GB** for scran and SpaNorm | 100 to 400 GB per dataset |

The manuscript datasets were run on an HPC cluster. The core and memory
figures above are what a run of a configuration in
[`sample_configs/`](../sample_configs/) requests per step: 2 cores by default,
6 for scran and SpaNorm, 2 or 4 for the HVG (highly variable gene) benchmark,
8 for the spatial niche step in eleven configurations and 4 in the others, and
1 for two small tasks (`control_features` and `niche_pairwise_ari`). The 4
cores of the niche step and the 1 core of the two small tasks are the requests
written in `run_BISTRO.nf`; the configurations set every other figure.
Normalized matrices are written as dense CSV, which drives the disk figures: a
single 18k-plex layer is 20 to 32 GB.

## Typical install time

On a normal desktop with a broadband connection:

| Step | Time |
|---|---|
| Clone | seconds |
| Nextflow and Java | 1 to 2 min |
| System libraries | 1 to 3 min |
| Python environment (conda and pip) | **2 min 06 s**, measured |
| R packages | **1 to 3 hours** |
| **Total** | **roughly 1.5 to 3.5 hours**, nearly all of it R |

The Python step was measured on 4 cores: 2 min 06 s for a 1.5 GB environment,
verified by importing every module the pipeline uses, generating the demo
dataset and reading it back through the loader of the pipeline. The R step
varies with what CRAN and Bioconductor ship as binaries for the platform: on
Linux, `BiocManager` builds most packages from source, and Seurat, DESeq2 and
their dependencies are the slow part; on macOS, binaries are usually
available and the step takes 15 to 30 minutes; with an existing
Bioconductor 3.20 installation it can take minutes.
