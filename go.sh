#!/bin/bash
# Использование:  ./go.sh <пример.cpp> <каталог_для_запусков>
# Пример:         ./go.sh examples/lid_cavity.cpp runs
set -e

if [ "$#" -ne 2 ]; then
    echo "Usage: ./go.sh <source.cpp> <run_directory>"
    exit 1
fi

ROOT="$(cd "$(dirname "$0")" && pwd)"
SRC="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
BASE_DIR="$2"
START_TIME=$(date "+%Y-%m-%d_%H-%M-%S")
RUN_DIR="$BASE_DIR/$START_TIME"
CXX="${CXX:-clang++}"      # можно задать другой компилятор:  CXX=g++ ./go.sh ...

mkdir -p "$RUN_DIR/res"
date "+%Y-%m-%d %H:%M:%S %Z" > "$RUN_DIR/start_time.txt"
cp "$SRC" "$RUN_DIR/"      # сохраняем исходник запуска рядом с результатами

echo "Compiling..."
"$CXX" -std=c++17 -O3 -DNDEBUG -I "$ROOT/include" "$SRC" -o "$RUN_DIR/lbm"
echo "Compilation successful."
echo "Results directory: $RUN_DIR"

cd "$RUN_DIR"
./lbm
