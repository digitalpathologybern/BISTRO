#!/usr/bin/env bash
# ============================================================================
# BISTRO demo runner
# ----------------------------------------------------------------------------
# Generates the simulated demo dataset and runs the full BISTRO pipeline on it,
# locally, in minutes.
#
#   bash examples/demo-dataset/run_demo.sh
#
# Prerequisites: the Python environment installed from
# envs/requirements-lock.txt active, the R packages installed with
# envs/install_R_packages.R, and nextflow on PATH. See the "Installation"
# section of the top-level README.
#
# Results land in examples/demo-dataset/demo_output/, with the HTML report at
# examples/demo-dataset/demo_output/BISTRO_report.html.
# ============================================================================

set -euo pipefail

DEMO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${DEMO_DIR}/../.." && pwd)"

echo "BISTRO demo"
echo "  repo      : ${REPO_DIR}"
echo "  demo dir  : ${DEMO_DIR}"
echo

# ---- Check prerequisites ---------------------------------------------------
missing=0
for cmd in python Rscript nextflow; do
    if ! command -v "${cmd}" >/dev/null 2>&1; then
        echo "ERROR: '${cmd}' not found on PATH." >&2
        missing=1
    fi
done
if [ "${missing}" -ne 0 ]; then
    echo >&2
    echo "Install and activate the BISTRO environment before running the demo:" >&2
    echo "    conda create -n bistro -c conda-forge python=3.11.8 setuptools=69.1.0 numpy=1.26.4 packaging=24.1 openjdk=17" >&2
    echo "    conda activate bistro" >&2
    echo "    pip install --no-deps -r ${REPO_DIR}/envs/requirements-lock.txt" >&2
    echo "R packages (needs R 4.4 or newer):" >&2
    echo "    Rscript ${REPO_DIR}/envs/install_R_packages.R" >&2
    echo "Nextflow and the system libraries: see \"Installation\" in ${REPO_DIR}/README.md" >&2
    exit 1
fi

# ---- 1. Generate the simulated inputs --------------------------------------
# PYTHONPATH is cleared for every Python call below. On systems with
# environment modules, a loaded module can put the site-packages of its own
# Python on PYTHONPATH (the GDAL module of the cluster of the runs does), and
# a conda interpreter honours it: Python then imports a numpy built for a
# different interpreter and stops with "Importing the numpy C-extensions
# failed". Clearing it costs nothing on a normal desktop, where PYTHONPATH is
# usually unset anyway.
echo "==> [1/4] Generating the simulated dataset"
env -u PYTHONPATH python "${DEMO_DIR}/make_demo_dataset.py" --output_dir "${DEMO_DIR}"
echo

# ---- 2. Convert the reference profiles to the .RData InSituType expects -----
echo "==> [2/4] Building the InSituType reference"
Rscript "${DEMO_DIR}/make_demo_reference.R" \
    "${DEMO_DIR}/demo_reference_profiles.csv" \
    "${DEMO_DIR}/demo_reference.RData"
echo

# ---- 3. Run the pipeline ---------------------------------------------------
# PYTHONPATH is cleared here too, not just for the calls above: Nextflow hands
# its environment to every task it spawns, so a polluted PYTHONPATH would
# otherwise resurface inside the pipeline processes rather than in this script.
echo "==> [3/4] Running BISTRO"
cd "${REPO_DIR}"
env -u PYTHONPATH nextflow run "${REPO_DIR}/run_BISTRO.nf" -profile full -c "${DEMO_DIR}/demo.config"
echo

# ---- 4. Verify against the injected ground truth ----------------------------
echo "==> [4/4] Verifying outputs against the ground truth"
env -u PYTHONPATH python "${DEMO_DIR}/check_demo.py" \
    --demo_dir "${DEMO_DIR}" \
    --output_dir "${DEMO_DIR}/demo_output"
VERIFY_EXIT=$?

echo
echo "Demo complete."
echo "  report        : ${DEMO_DIR}/demo_output/BISTRO_report.html"
echo "  ground truth  : ${DEMO_DIR}/ground_truth.json"
echo "  verification  : exit ${VERIFY_EXIT} (0 = all checks passed)"
echo
echo "The checks are explained in ${DEMO_DIR}/README.md"

exit ${VERIFY_EXIT}
