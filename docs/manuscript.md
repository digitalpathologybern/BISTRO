# The runs of the manuscript

Every per-slide result of the BISTRO stages in the manuscript (batch effect,
transformation, HVG (highly variable gene) selection and benchmark,
annotation, pathway analysis, spatial niches) comes from this pipeline, run
once per dataset with the configuration in
[`sample_configs/`](../sample_configs/) and `-profile full`. Such a run
executes every stage, the batch-effect evaluation and the spatial niche step
included; the in-house configuration leaves out the HVG benchmark and the
niche step. The cross-dataset tables, the reference table of the decision
summary and the data panels of the figures are built from the run folders by
[BISTRO-benchmark](https://github.com/digitalpathologybern/BISTRO-benchmark).
The quality control that produced the input archives is not part of this
repository (see [Inputs](usage.md#inputs)), and the other analyses of the
manuscript, in `experiments/` of BISTRO-benchmark (among them the
quality-control signals per field of view (FOV) of Supplementary Fig. 19, the
custom add-on genes, the FOV provenance and the computational cost), compute
their per-slide results there.
The paths of the configurations are those of the cluster of the runs; how to
run them elsewhere: [Running on a cluster](usage.md#running-on-a-cluster).

Short names: FOV, field of view; TMA, tissue microarray; scRNA-seq,
single-cell RNA sequencing; PCA, principal component analysis; ARI, adjusted
Rand index; GSVA, gene set variation analysis.

## Running them

One invocation per dataset:

```bash
for cfg in sample_configs/*.config; do
    nextflow run run_BISTRO.nf -c "$cfg" -profile full
done
```

The 21 benchmark configurations run the HVG benchmark and the niche step and
annotate at every HVG fraction; the in-house configuration switches the two
steps off with its own `skip_hvg_bench = true` and `skip_niche = true`. In
practice each run was submitted on its own: a single 18k-plex dataset requests
up to 768 GB per task for the scran and SpaNorm steps and writes 100 to 400 GB
of intermediate matrices. The 21 benchmark runs finished in 11 to 52 hours of
elapsed time each (median 16 hours), with their tasks in parallel on a
cluster. The `process` and `executor` blocks of the configurations, and their
`color_list`, belong to that cluster: on another system, replace them as
described in [Running on a cluster](usage.md#running-on-a-cluster).

## The 22 configurations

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

`hvgThreshold = '0.75'` throughout. CosMx datasets use `separate_fovs = '1'`;
MERSCOPE and Xenium use `'0'`. The configurations also set `add_global`, which
no step reads. The exceptions:

- `xenium-cancerBreast-5k.config`, `xenium-cancerOvarian-5k.config` and
  `xenium-cancerCervical-5k.config` use `separate_fovs = '1'`: the only Xenium
  datasets run per FOV, because of the 5,000-plex panel.
- `TMA_1404.config`, the in-house configuration, is the only one with
  `skip_hvg_bench = true` and `skip_niche = true`, and the only one with
  `vc_column = 'patient'` (a TMA carries several patients per slide) and
  `fixed_effect_column = 'location'`.
- `cosmx-cancerLiver-1k.config` is the only one that sets
  `restore_published = true` explicitly.

Each configuration requests resources in its `process` block: 2 CPUs, 256 or
512 GB and 23 hours by default, and 6 CPUs and 768 GB for scran and the two
SpaNorm layers; the HVG benchmark requests 2 or 4 CPUs and 128 to 320 GB per
task. For the spatial niche step, the configurations of the eleven largest
slides (392,862 cells or more) request 8 CPUs per layer task: the six
`cosmx-crc-18k-*` configurations, `cosmx-cancerLiver-1k`,
`merscope-coloncancer-500-p1`, `merscope-livercancer-500-p1`,
`xenium-cancerBreast-5k` and `xenium-cancerCervical-5k`; the others keep the
4 CPUs of the process. `cosmx-crc-18k-11.config` also requests 96 GB per layer
task of the niche step, where the process requests 64 GB.

## scRNA-seq references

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

## Random seeds

Every stochastic step that changes a result has a fixed seed:

| Step | Script | Seed |
|---|---|---|
| SpaNorm | `bin/normalization/spanorm.R` | `set.seed(0)` |
| scran (the subsample of up to 50,000 cells for the size factors) | `bin/normalization/scran_norm.R` | `set.seed(42)` |
| scTransform (its subsample of 5,000 cells) | `bin/normalization/scTransform_norm.R` | the `seed.use` default of Seurat's `SCTransform`, 1448145 |
| Bootstrap interval of the FOV variance | `bin/evaluation/batch_effect.py`, `utils/helpers.py` | 42; draw b uses 42 + b |
| Subsample of 50,000 cells of the batch-effect cell overview | `bin/evaluation/batch_effect.py` | 42 |
| HVG benchmark (PCA, neighbours, Leiden, bootstraps, random gene sets, repeats) | `bin/evaluation/hvg_benchmark.py` | `hvg_seed` (42 in every config); bootstrap b uses `hvg_seed` + b, the random gene sets `hvg_seed` + 9999, repeat r `hvg_seed` + r |
| Spatial niches (PCA, Leiden) | `bin/evaluation/niche_identification.py` | `niche_seed` (1234); replicate i uses `niche_seed` + i |
| Subsamples and jitter of the report | `bin/report/generate_report.py`, `utils/helpers.py` | 0 |
| Demo dataset | `examples/demo-dataset/make_demo_dataset.py` | 42; the per-FOV signal columns 43 |

The cell-type annotation (`insitutypeML`, supervised) draws no random numbers.
The colours of the cell types (`bin/plotters/create_colormap.R`) are drawn
without a seed; they change the plots, not a result. The GSVA plot, disabled
by default, sets `set.seed(123)`.

## Launch settings

The runs were launched with `-profile full` and further `-c` files, not part
of this repository, that set where a run writes and how its jobs are submitted
to the scheduler: the output folder and the work directory of each run
(`output_folder_path`, `workDir`), `restore_published = false`,
`executor.queueSize = 64` (the sample configurations hold 25), retries of a
job submission that the scheduler refused, a common prefix of the job names,
and memory and time requests per run (the HVG benchmark of `cosmx-crc-18k-11`
requested 256 GB on every attempt, where its configuration requests 320 GB).
None of these settings changes what a run computes.

## Where each result comes from

| Analysis of the manuscript | Output of a run |
|---|---|
| FOV batch effect (τ², the variance of the FOV random intercepts; likelihood-ratio test; drift) | `evaluation/batch_effect/<datasetName>_batch_effect_summary.csv` |
| Transformation and mean-variance | `evaluation/transformation/<datasetName>_transformation_summary.csv` |
| HVG selection benchmark | `evaluation/hvg_benchmark/` |
| Annotation agreement | `evaluation/annotation_agreement/<datasetName>_pairwise_ari_0.75.csv` |
| Spatial niches | `evaluation/niche/` |
| Diagnostic figures of one dataset | `BISTRO_report.html` and the `plots/` folder |

The cross-dataset panels of the manuscript aggregate these tables over the 21
benchmark slides; the scripts that draw them are in BISTRO-benchmark.
