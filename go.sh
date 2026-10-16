
#!/bin/bash

set -e

if [ "$#" -ne 1 ]; then
    echo "Usage: ./go.sh <run_directory>"
    exit 1
fi

BASE_DIR="$1"
START_TIME=$(date "+%Y-%m-%d_%H-%M-%S")
RUN_DIR="$BASE_DIR/$START_TIME"

# Create directories
mkdir -p "$RUN_DIR/res"

# Save start time
date "+%Y-%m-%d %H:%M:%S %Z" > "$RUN_DIR/start_time.txt"

echo "Compiling..."
clang++ -std=c++17 -O3 -DNDEBUG ./*.cpp -o "$RUN_DIR/lbm"

echo "Compilation successful."
echo "Results directory: $RUN_DIR"

# Run from the results directory
cd "$RUN_DIR"
./lbm
