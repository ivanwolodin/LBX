
#!/usr/bin/env bash
set -euo pipefail

if [[ $# -eq 0 ]]; then
    echo "Usage: $0 <destination>"
    exit 1
    fiv

timestamp() {
    date +%d-%m-%Y_%H-%M-%S
}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

mkdir -p "$1"
DESTINATION="$(cd "$1" && pwd)"
RUN_DIR="${DESTINATION}/$(timestamp)"

mkdir -p "$RUN_DIR/res"
mkdir -p "$RUN_DIR/isolines"

cp "$SCRIPT_DIR/utility_scripts/field_plotter.py" "$RUN_DIR/"
cp "$SCRIPT_DIR/utility_scripts/isolines_plotter.py" "$RUN_DIR/"

echo "Submitting LBM job..."

JOB_ID=$(sbatch --parsable \
    --job-name=lbm \
    --ntasks=1 \
    --cpus-per-task=1 \
    --mem=4G \
    --time=12:00:00 \
    --chdir="$RUN_DIR" \
    --output="$RUN_DIR/slurm-%j.out" \
    "$SCRIPT_DIR/job.sbatch" \
    "$SCRIPT_DIR" \
    "$RUN_DIR")

echo "Job ID: $JOB_ID"

echo "$JOB_ID" > "$RUN_DIR/jobID.txt"

echo "Results directory: $RUN_DIR"
echo "Submitted successfully!"
