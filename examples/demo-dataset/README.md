# BISTRO demo dataset

A small, fully simulated imaging-based spatial transcriptomics dataset that
runs the BISTRO pipeline on one machine in minutes (every stage except the
pathway analysis, which `demo.config` switches off), with **no access to the
manuscript data required**.

Short names in this README: ARI, adjusted Rand index; NMI, normalized mutual
information; LRT, likelihood-ratio test; BIC, Bayesian information criterion
(ΔBIC, the BIC of the model without the field-of-view effect minus that of
the model with it); NB, negative binomial; REML, restricted maximum
likelihood; CI, confidence interval; HPC, high-performance computing.

It serves two purposes:

1. **A runnable demo**: proves the installation works end to end.
2. **A correctness check**: the simulation plants a known ground truth, so a
   run can be verified against what was injected rather than merely observed to
   finish.

It also acts as the executable specification of the `filtered.zarr` input
schema documented in the [top-level README](../../README.md#input-data): if the
prose and `make_demo_dataset.py` ever disagree, the script is correct.

---

## Running it

The demo needs the environment of the
[Installation](../../README.md#installation) section of the top-level README:
the Python environment installed from `envs/requirements-lock.txt`, the R
packages installed with `envs/install_R_packages.R`, and Nextflow on `PATH`.

```bash
conda activate bistro          # installed from ../../envs/requirements-lock.txt
bash run_demo.sh
```

`run_demo.sh` does four things: generates the simulated inputs, converts the
reference profiles into the `.RData` InSituType expects, runs the pipeline
with `demo.config` under `-profile full`, the configuration in which the
quality-control signal diagnostic per field of view (FOV) that `demo.config`
enables is honoured, and verifies the outputs against the ground truth (see
[Verifying a run](#verifying-a-run)).

To regenerate only the data:

```bash
python make_demo_dataset.py --output_dir .
Rscript make_demo_reference.R demo_reference_profiles.csv demo_reference.RData
```

Generation is deterministic given `--seed` (default 42), so the same seed
always yields byte-identical inputs.

Results land in `demo_output/`, with the report at
`demo_output/BISTRO_report.html`.

### On an HPC cluster

`run_demo.sh` runs everything in the foreground, which is fine on a laptop but
should not be done on a login node. On the University of Bern cluster, submit
it as a single job instead:

```bash
sbatch examples/demo-dataset/run_demo_slurm.sbatch
```

That allocates one node, generates the data, runs the pipeline with
`demo.cluster.config` layered on top of `demo.config` (which adds the
`module load` blocks per process label), and finishes by verifying the
outputs. Export `BISTRO_HPC_WORKSPACE` (the workspace whose `Workspace` module
is loaded) and `BISTRO_R_LIBS` (the R library that holds the BISTRO packages)
before submitting; neither has a default. Adjust `--partition` and the module
lines for your site.

The overlay keeps `demo.config` itself free of any cluster assumptions, so the
same config works unchanged off-cluster.

### Verifying a run

```bash
python check_demo.py --demo_dir . --output_dir demo_output
```

This compares the run against `ground_truth.json` and exits non-zero if any
check fails, so it can be used as a regression test. It distinguishes two
kinds of result:

* `[CHECK]` is a principled pass/fail: a hypothesis test, the sign of an
  effect, or whether a confidence interval covers the injected value. These
  determine the exit code.
* `[INFO]` is a magnitude whose expected range has to be established from a
  reference run. Reported, never failed on.

The checks are described in the table below. A run launched with
`skip_batch_effect = true` is verified with `check_demo.py --skip_batch_effect`:
the batch-effect outputs must then be absent, the report must record the stage
as skipped by configuration, and the checks against the injected batch effect
are reported as skipped. A run without `-profile full` does not compute the
per-FOV signal diagnostic, and its checks are reported as skipped.

### Reference run

For calibration, a verified run of the committed inputs (seed 42, 4 cores,
8 GB, Nextflow 24.04.4, R 4.4.2):

| | |
|---|---|
| Wall time | 11 min 27 s |
| Peak memory | 2.5 GiB |
| Nextflow tasks | 67 |
| Report | 2.3 MB, self-contained HTML |
| Verification | 24 checks passed, 0 failed |

Headline numbers from that run:

| Quantity | Injected | Recovered |
|---|---|---|
| FOV variance τ² | 0.04580 | 0.04084 (ratio 0.89) |
| Drift slope per FOV | −0.02331 | −0.02129 |
| Drift correlation | r = −0.519 | r = −0.503 |
| Cell types | 5 | ARI = 1.000 |
| Marker genes in the top 25 % of highly variable genes (HVG) | 40 planted | 26 recovered, 10 expected by chance (p = 1.2 × 10⁻⁹) |
| Mean-variance slope, raw counts | NB, θ = 10 | 1.288 (→ −0.031 under log(x+0.5)) |
| LRT for the FOV effect | n/a | p ≈ 0, ΔBIC = 1620.1 |
| End-to-end bias shift over the 16 FOVs | n/a | 37.6 % |
| Intensity column carrying 0.5 `u_f` | shares the FOV effect | cross-signal r = 0.981 with the library-size intercepts, LRT p = 1.4 × 10⁻⁵¹ |
| Niches of the `none` layer (λ = 0.8, resolution 0.8) | 3 tissue regions | 9 niches, NMI with the regions 0.514 |

Exact values will shift slightly with the threading of the linear algebra
library (BLAS) and with package versions; the checks are written to tolerate
that.

---

## What gets generated

| File | Contents |
|---|---|
| `demo_filtered.zarr` | SpatialData archive, table `filtered`, the pipeline input |
| `demo_tissue_annotations.csv` | tissue region per cell, the batch-effect model's fixed effect |
| `demo_reference_profiles.csv` | genes × cell types, mean expression |
| `demo_reference.RData` | the above as `profile_matrix`, for InSituType |
| `demo_color_list.txt` | colour list for `create_colormap.R` |
| `ground_truth.json` | simulation parameters **and realised values** |

The inputs are committed to the repository as well as being reproducible from
the generator, so the demo can be inspected without running anything.
`demo_reference.RData` is the one exception: it is rebuilt from
`demo_reference_profiles.csv` by `make_demo_reference.R`, since generating it
requires R.

`demo_output/`, the pipeline's results, is deliberately **not** committed. It
is fully reproducible from the inputs above, it is two orders of magnitude
larger than them, and it contains machine-specific paths, so a committed copy
would generate noisy diffs and risk drifting out of sync with the code.

---

## The simulation

2000 cells × 200 genes, on a 4 × 4 grid of 510.72 µm FOVs (the CosMx
convention, so `assignFOV` takes the native-FOV path), across 3 tissue regions
and 5 cell types.

Tissue regions are **concentric rings** about the slide centre (a tumour core,
a stromal rim, an immune periphery) rather than bands. This matters more than
it looks. The batch-effect model is
`log_LS ~ C(tissue_annotations) + (1|FOV)`, and the drift analysis regresses
the per-FOV random intercepts on the FOV index. Horizontal bands are nearly
collinear with a row-major FOV index (|r| = 0.84 on this grid), so the tissue
fixed effect would absorb the injected acquisition drift and the drift
analysis would find almost nothing. Radial distance
is symmetric about the middle rows, so it is nearly uncorrelated with
acquisition order (r ≈ 0.00) while staying spatially contiguous, which the
HVG spatial-coherence phase needs.

Counts are negative-binomial,

```
log s_i = u_f(i) + e_i                       per-cell log size factor
u_f     = DRIFT_SLOPE · centred_fov_index + N(0, FOV_NOISE_SD²)
mu_ig   = s_i · exp(beta[k(i), g] + gamma[t(i), g])
y_ig    ~ NB(mean = mu_ig, dispersion = theta)
```

which reproduces the `Var = mu + mu²/theta` mean-variance relationship that the
transformation analysis is built to characterise, at a realistic ~40 % zero
fraction.

Five things are deliberately planted:

| Injected | Recovered by |
|---|---|
| per-FOV offset `u_f`, of known variance | the random-intercept variance τ² of the mixed-effects linear model (MELM) |
| systematic decline in `u_f` across FOV index | `drift_slope` / `drift_pearson_r` |
| 40 cell-type marker genes carrying the between-type variance | HVG selection |
| 5 cell types with distinct profiles | InSituType annotation |
| a per-cell intensity column (`mean_dapi`) carrying half of `u_f`, beside a system-probe count without a FOV effect and a per-FOV unassigned-transcript fraction | the per-FOV quality-control signal diagnostic: the FOV effect of the intensity and its correlation with that of library size |

The three simulated tissue regions are laid out in space, so the spatial niche
step computes its enrichment against them.

Gene symbols are real and free of `-`, `_`, `:`, `/` and spaces, so they pass
through the R stages' name normalization unchanged.

---

## Checking a run against the ground truth

`ground_truth.json` holds both the nominal parameters and the **realised**
values for the generated draw. The realised values are what a run should
recover.

| Check | Ground truth | Pipeline output |
|---|---|---|
| FOV batch effect is detected | `batch_effect.u_fov` is non-zero by construction | `lrt_pvalue` in `evaluation/batch_effect/BISTRO-Demo_batch_effect_summary.csv` should be far below 0.05, and `delta_bic` strongly positive, for the `none` layer |
| Magnitude of the batch effect | `batch_effect.realised_var_u_fov` | `var_random_intercept_reml`, same file, `none` layer, judged against the χ² sampling band for 16 FOVs (see below) |
| Acquisition drift | `batch_effect.realised_drift_slope` and `realised_drift_pearson_r` | `drift_slope` and `drift_pearson_r`, same file (the regression of the FOV random intercepts on the FOV index); sign must match and the correlation should track the realised one |
| Layer classes | every cell of `cp100`, `cp10k` and `cpm` has the same total by construction; at 2,000 cells scran computes its size factors; scTransform is a matrix of residuals | same file: `fit_status` is `not_applicable_constant_library_size` with an empty `delta_bic` for the three constant-sum layers; `response_class` is `library_size` for `scran` and `none`, and `pearson_residual` with `response_scale` `residual_mean` and a finite `icc_reml` for `scTransform`; eleven rows, each with a `fit_status` |
| BIC convention | none (a property of the two criteria) | `bic_no_fov` of the `none` layer exceeds the plain BIC of the linear model, recomputed from `BISTRO-Demo_batch_effect_models.pkl`, by log(2000): both criteria count the residual variance, so `delta_bic` is the LRT statistic minus log(n_cells) |
| End-to-end bias shift | none (a formula) | `bias_shift_pct` of the `none` layer equals 100 (exp(15 × abs(`drift_slope`)) − 1): the fitted difference between the last and the first of the 16 FOVs |
| Cell types | `obs['true_cell_type']` in the zarr | `annotation/1.0_HVG_none_annotation.csv`; labels are recovered only up to a permutation, so score with adjusted Rand index, not accuracy |
| Marker genes | `hvg.all_marker_genes` | the `none` column of `hvg/top_0.25_selected_hvg_per_method.csv` should be enriched for them relative to chance |
| Mean-variance behaviour | `nb_dispersion_theta` | the raw log-log slope in `evaluation/transformation/BISTRO-Demo_transformation_summary.csv` should sit between 1 and 2 (Poisson to NB) and fall towards 0 under variance-stabilising transformations |

**On τ².** The mixed-effects estimate is not expected to match
`realised_var_u_fov` exactly. It is a REML estimate from 16 groups, so it is
shrunk toward zero, and it is fitted on `log1p(library size)` rather than on
the latent log size factor. `check_demo.py` therefore tests it against the
sampling band that any variance estimate from *k* groups inherits,
`(k−1)/χ²_{0.975,k−1}` … `(k−1)/χ²_{0.025,k−1}`. For k = 16 that is a ratio of
0.55 to 2.40, rather than against an arbitrary tolerance.

**On drift: compare against the realised value, not the nominal one.** With
only 16 FOVs the drift actually present in a given draw scatters widely around
`DRIFT_SLOPE`. The generator therefore records `realised_drift_slope` and
`realised_drift_pearson_r`, the regression of the simulated offsets `u_fov` on
the FOV index, and those are what the pipeline can recover. The nominal
parameter is a property of the generative model; the realised value is a
property of the data on disk.

This also sets the choice of `DRIFT_SLOPE`. With a slope of −0.018 the drift
is comparable to the FOV noise, and the seed-42 draw lands at r = −0.16, in
the bottom 4 % of draws, which leaves the drift analysis almost nothing to
find. The value in the generator makes the systematic component dominant, so
the demonstration holds across seeds rather than depending on a lucky one.

**On the bootstrap CI.** `var_ci_lower` … `var_ci_upper` comes from
`bootstrap_var_ci()` with the cluster scheme: the 16 FOVs are resampled with
replacement, each draw relabelled as a FOV of its own, and the model is
refitted. It is the interval of τ² as a variance component, so it carries the
uncertainty about which 16 offsets were drawn. At k = 16 it spans roughly
±70 % and is expected to cover the injected value most of the time.
`check_demo.py` reports it without failing on it. The same draws give the
interval of the FOV variance share (`icc_ci_lower` … `icc_ci_upper`).

---

## How the demo config differs from the manuscript settings

`demo.config` is tuned for speed on a laptop and is **not** a template for real
runs. Copy from [`../../sample_configs/`](../../sample_configs/) instead.

| Parameter | Demo | Manuscript |
|---|---|---|
| `hvg_fractions` | `0.25 1.0` | `0.1 0.25 0.5 0.75 1.0` |
| `annotation_fractions` | `0.25 1.0`, set explicitly | the configured HVG threshold (`hvgThreshold`, 0.75 by default) with `-profile diagnose`, every fraction with `-profile full` |
| `hvg_n_bootstrap` | 10 | 100 |
| `hvg_n_random_repeats` | 2 | 5 |
| `n_boot_ci` | 20 | 200 |
| `skip_pathway` | `true` | `false` |
| `fovSignals` | enabled, `mean_dapi` as the intensity column, `unassigned_transcript_fraction` for the assignment fraction | off |
| niche grid | the workflow defaults (λ 0, 0.2, 0.8; resolutions 0.5, 0.8, 1.0), 2 CPUs and 4 GB per layer | the same grid, 4 CPUs and 64 GB per layer as requested in the process; 8 CPUs in eleven sample configs, 96 GB in one |
| `restore_published` | `false` | `true`, the workflow default, in the sample configs; the benchmark runs were launched with `false` (see [Launch settings](../../README.md#launch-settings)) |
| executor | `local` | `slurm` |

`1.0` has to stay in `hvg_fractions`: the HVG benchmark's reference labels are
the InSituType calls at 100 % HVG on the `none` normalization, and
`hvgThreshold` must name one of the fractions actually computed.
`annotation_fractions` names both demo fractions explicitly because the
verification reads the `1.0` annotation and the agreement at `hvgThreshold`;
this also overrides the profiles of `nextflow.config` for the demo, and
`skip_hvg_bench` is left unset so that `-profile diagnose` can still skip the
benchmark (the verification then reports it as missing, by design: it checks
the full configuration).

Pathway analysis is off because `bin/plotters/pathway_analysis_HVG.R` needs
`GOfuncR` and `msigdbr`, and the `pathway_analysis_hvg` process issues a
`module load CMake` that only exists on an HPC with environment modules.

SpaNorm runs in global rather than per-FOV mode (`separate_fovs = '0'`): at
~125 cells per FOV the demo sits below the 300-cell threshold at which
`spanorm.R` merges FOVs for spline stability, so per-FOV mode would collapse
them into a single group anyway.

---

## Adapting it

The constants at the top of `make_demo_dataset.py` control the simulation:
`N_CELLS`, `N_GENES`, `FOV_GRID`, `DRIFT_SLOPE`, `FOV_NOISE_SD`, `THETA`,
`MARKER_LOG_FC` and the cell-type and tissue-region definitions.

Two are worth understanding before changing them:

* **`FOV_GRID`** sets the number of groups the mixed-effects model estimates
  τ² from. Fewer FOVs means a noisier, more heavily shrunk estimate.
* **`THETA`** is the negative-binomial dispersion. Lowering it increases
  overdispersion and makes variance stabilisation harder, which is useful for
  stress-testing the transformation analysis.

To simulate a rasterized platform instead, set `technology` to `Xenium` or
`MERSCOPE` in `demo.config` and drop the `fov` column from `obs`; `assignFOV`
will then generate both row-primary and column-primary pseudo-FOVs and the
report will include the scan-direction drift comparison.
