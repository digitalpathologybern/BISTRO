#!/usr/bin/env bash
# ============================================================================
# BISTRO sample local launcher
# ----------------------------------------------------------------------------
# Launches the BISTRO Nextflow pipeline for one dataset; the executor of the
# config decides where the tasks run (the sample configs submit them to Slurm)
#
# Usage:
#   1. Copy this script next to your data:
#        cp examples/run_bistro_local.sh my_run.sh
#   2. Edit the four paths in the USER CONFIGURATION block below.
#   3. Run it:
#        bash my_run.sh
#
# Notes:
#   * BISTRO is heavy: on slides of several hundred thousand cells, the
#     transformation analysis, SpaNorm, scTransform and the selection of
#     highly variable genes (HVG) can each peak at several hundred GB of RAM.
#     For large slides you almost certainly want an HPC / cloud node, not a
#     laptop.
#   * Each dataset should use its OWN  NXF_CACHE  and  WORK_DIR  to avoid
#     Nextflow lock conflicts when running multiple BISTRO jobs in parallel.
# ============================================================================

set -euo pipefail

# ───── USER CONFIGURATION ───────────────────────────────────────────────────
# Absolute path to the cloned BISTRO repository (containing run_BISTRO.nf).
BISTRO_DIR="/path/to/BISTRO"

# Dataset config file: a copy of examples/new_dataset.config, or one of sample_configs/.
CONFIG_PATH="${BISTRO_DIR}/sample_configs/xenium-cancerBreast-5k.config"

# Per-run launch directory: Nextflow is started here and keeps its log and
# its .nextflow/ folder in it. The task work directories go to
# ${WORK_DIR}/work unless the config sets workDir, as the sample configs do:
# a workDir of the config takes precedence over NXF_WORK.
# Use a fresh directory for each dataset.
WORK_DIR="${HOME}/bistro_runs/xenium-cancerBreast-5k"

# Per-run Nextflow cache (.nextflow/ history, plugin cache, lock files).
NXF_CACHE="${HOME}/.nextflow/cache/xenium-cancerBreast-5k"
# ────────────────────────────────────────────────────────────────────────────

mkdir -p "${WORK_DIR}" "${NXF_CACHE}"
cd "${WORK_DIR}"

export NXF_HOME="${NXF_CACHE}"
export NXF_WORK="${WORK_DIR}/work"

echo "BISTRO launcher"
echo "  repo      : ${BISTRO_DIR}"
echo "  config    : ${CONFIG_PATH}"
echo "  work dir  : ${WORK_DIR}"
echo "  nxf cache : ${NXF_CACHE}"
echo

# Run Nextflow. -profile selects the configuration of BISTRO: diagnose, the
# lightweight diagnostic configuration for a new dataset, or full, which adds
# the HVG (highly variable gene) benchmark and the spatial niche step.
nextflow run "${BISTRO_DIR}/run_BISTRO.nf" \
    -c       "${CONFIG_PATH}" \
    -profile diagnose

NF_EXIT=$?
echo ">>> Nextflow exited with code ${NF_EXIT}"
exit ${NF_EXIT}
