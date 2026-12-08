# Changelog

## 0.1.0 (2026-12-08)

First release of BISTRO: a Nextflow (DSL2) workflow that takes a
quality-controlled SpatialData zarr archive of a CosMx, Xenium or MERSCOPE
slide, with its tissue regions and, for the cell types, a single-cell RNA
sequencing reference, and writes a self-contained HTML report.

- **Preprocessing:** FOV (field of view) assignment, 11 normalizations
  (`none`, `cpm`, `cp10k`, `cp100`, `tmm`, `scran`, `deseq2`, `areaNorm`,
  `scTransform`, `spanorm-logpac`, `spanorm-pearson`) and HVG (highly variable
  gene) selection at each fraction of `hvg_fractions`.
- **Diagnostics, for each normalization:** the FOV batch effect (a
  mixed-effects linear model of the library size of each cell, or of its mean
  residual on the two Pearson-residual layers, with a random intercept per
  FOV, and the drift of the FOV intercepts along the FOV order; not fitted to
  the layers whose library size is constant: `cpm`, `cp10k`, `cp100`, and
  `scran` above 50,000 cells); variance stabilization; the pathway
  representation of the HVGs; cell types with InSituType and their agreement
  between normalizations; the goal metrics (spatial coherence and marker
  AUROC, the area under the receiver operating characteristic curve); the HVG
  benchmark; and spatial niches with BANKSY.
- **Per-FOV quality-control signals,** once per run, under `-profile full`
  with `fovSignals.enabled = true`: for each signal, the drift of its per-FOV
  effect along the FOV order and the correlation of that effect with the FOV
  effect of library size on the raw counts.
- **Report:** `BISTRO_report.html`, opened by a decision summary that places
  the diagnostics of the dataset against the benchmark slides of the
  manuscript where a benchmark value exists, with the band and action of
  Supplementary Table 1 where the manuscript gives one; `decision_summary.csv`
  holds its values, one row per quantity, with the benchmark median, range and
  percentile rank.
- **Profiles:** `diagnose`, for a first run on a new dataset, without the HVG
  benchmark, the goal metrics and the spatial niches (the last two can be
  switched on with `skip_goal_metrics = false` and `skip_niche = false`);
  `full` adds the HVG benchmark, whose last phase computes the goal metrics,
  and the spatial niches, and runs the cell typing and the pathway step at
  every HVG fraction.
- **Benchmark reference:** `reference/benchmark_reference_2026-12-01.csv`, the
  values of the 21 benchmark slides that the decision summary compares
  against; `reference/benchmark_reference_2026-12-01.json` records the commits
  of this repository that computed them.
- **Also included:** the configurations of the 22 runs of the manuscript
  (`sample_configs/`), a simulated demo dataset with a known ground truth and
  the checks of its outputs (`examples/demo-dataset/`), the Python lock file
  and the R installers, one of them pinned to the versions of the manuscript
  environment (`envs/`), and 134 unit tests (`tests/`).
- **Known limitations:** tested on Rocky Linux 9.7 with Nextflow 24.04.4
  (expected to work with 23.04 to 24.04); the pathway step runs
  `module load CMake` and downloads the MSigDB gene sets at its first use (set
  `skip_pathway = true` on a system without environment modules or network
  access); building the input archive from a vendor export is not part of
  this repository.

Requirements and installation: [README](README.md#system-requirements).
