
#!/usr/bin/env bash

set -euo pipefail

SOURCE_DIR="$1"
RUN_DIR="$2"

echo "=================================="
echo "LBM calculation"
echo "Date: $(date)"
echo "Node: $(hostname)"
echo "Job ID: $SLURM_JOB_ID"
echo "CPUs: $SLURM_CPUS_PER_TASK"
echo "=================================="

cd "$RUN_DIR"

echo "Compiling..."

g++ -O3 -o lbm.out "$SOURCE_DIR/main.cpp"

echo "Compilation finished."
echo "Starting simulation..."

./lbm.out

echo "=================================="
echo "Simulation finished."
echo "Date: $(date)"
echo "=================================="
