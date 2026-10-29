#!/bin/bash

set -e

if [ "$#" -ne 1 ]; then
    echo "Usage: ./go.sh <run_directory>"
    exit 1
fi

BASE_DIR="$1"
START_TIME=$(date "+%Y-%m-%d_%H-%M-%S")
RUN_DIR="$BASE_DIR/$START_TIME"

mkdir -p "$RUN_DIR/res"

date "+%Y-%m-%d %H:%M:%S %Z" > "$RUN_DIR/start_time.txt"

# echo "Compiling with OpenMP..."
# clang++ -std=c++17 -O3 -DNDEBUG \
#     -Xpreprocessor -fopenmp \
#     -I"$(brew --prefix libomp)/include" \
#     -L"$(brew --prefix libomp)/lib" \
#     -lomp \
#     ./*.cpp -o "$RUN_DIR/lbm"

echo "Compiling with OpenMP and aggressive -ffast-math..."
clang++ -std=c++17 -O3 -ffast-math -DNDEBUG \
    -Xpreprocessor -fopenmp \
    -I"$(brew --prefix libomp)/include" \
    -L"$(brew --prefix libomp)/lib" \
    -lomp \
    ./*.cpp -o "$RUN_DIR/lbm"

# echo "Compiling Sequential..."
# clang++ -std=c++17 -O3 -DNDEBUG ./*.cpp -o "$RUN_DIR/lbm"

echo "Compilation successful."
echo "Results directory: $RUN_DIR"

cd "$RUN_DIR"
./lbm
