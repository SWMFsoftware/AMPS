#!/bin/bash
# ==== version-controlled copy: header added 2026-11-30, not part of the code that ran ====
# Run copy: $COPS_OUTPUT_ROOT/jobs/q002_all_fits_summary_docx_test.sbatch (on Voyager: /data001/highresolu_vt/cops_output/jobs/q002_all_fits_summary_docx_test.sbatch)
# SHA256 of the run copy = SHA256 of this file without these header lines: 20d0b036af335a7635f97e6c03bc6c9b088cdb60491969f3928f7487c87b9d23
# Cluster paths, partition and account are as run (Voyager); change them to run elsewhere (README.md).
# WHAT: test of the 2026-11-30 all-fits document changes: inputs, check, build and validate into tests/
# RUN: sbatch -A general (writes tests/allfitsdoc_<job>/)
# ==== end of header ====
#SBATCH --job-name=cops_allfitsdoc_test
#SBATCH --partition=normal128cores
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --output=/data001/highresolu_vt/cops_output/jobs/logs/cops_allfitsdoc_test-%j.out
# Test of the 2026-11-30 summary-document changes (user: "rebuild the summary word doc"): q002_allheld_doc_inputs.py into a
# test folder, then q002_all_fits_summary_docx.py check with those inputs (every extractor dry-run), then a full build and
# validate into the test folder (the product is made by q002_all_fits_summary_docx.sbatch).
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
R=/data001/highresolu_vt/cops_output
A=/data001/highresolu_vt/AMPS
S=$R/figures_cluster/scripts
P=$R/tools/docx_venv/bin/python
O=$R/tests/allfitsdoc_$SLURM_JOB_ID
mkdir "$O"
cp -p "$0" "$O/q002_all_fits_summary_docx_test.sbatch.used"
{ git -C $A rev-parse HEAD; git -C $A status --short; } > "$O/git.txt"
bash -c 'echo 1000 > /proc/self/oom_score_adj; exec "$@"' heavy \
  $A/srcCG/LiouvilleCOPS_cuda/.venv/bin/python -I $S/q002_allheld_doc_inputs.py --out "$O/inputs"
$P -I $S/q002_all_fits_summary_docx.py check --observations $S/data/q002_all_fits_observations_20261121.json \
  --extra-summary "$O/inputs/allheld_summary_row.csv" --extra-active-area "$O/inputs/allheld_active_area.json"
$P -I $S/q002_all_fits_summary_docx.py build --out "$O/doc" --observations $S/data/q002_all_fits_observations_20261121.json \
  --jobs 4 --extra-summary "$O/inputs/allheld_summary_row.csv" --extra-active-area "$O/inputs/allheld_active_area.json"
$P -I $S/q002_all_fits_summary_docx.py validate --out "$O/doc"
echo "test finished rc 0"
