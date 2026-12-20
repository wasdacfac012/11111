#!/usr/bin/env bash
# For a fresh isolated run, supply an unused directory and a CPU number.
set -euo pipefail
d="$(cd "$(dirname "$0")" && pwd)"
w="$(realpath -m "$1")"
cpu="$2"
mkdir -p "$w"
cd "$d"
sha256sum -c freeze.sha256
cd "$w"
flags=(-std=c++17 -O3 -march=native)
python3 -B "$d/build.py" built.cpp
cmp built.cpp "$d/OrderTrial.cpp"
g++ "${flags[@]}" "$d/../v16c/Astra_V16c.cpp" -o v16c
g++ "${flags[@]}" "$d/../validation/local_scorer.cpp" -o local_scorer
g++ "${flags[@]}" "$d/../validation/AstraJoint.cpp" -o joint
g++ "${flags[@]}" built.cpp -o trial
OPENBLAS_NUM_THREADS=1 python3 -B "$d/panel.py" .
cmp panel/grid.csv "$d/grid.csv"
cmp panel/inputs.sha256 "$d/inputs.sha256"
taskset -c "$cpu" python3 -B "$d/paired.py" panel ./local_scorer ./v16c ./trial results grid,regular "$cpu"
taskset -c "$cpu" python3 -B "$d/../validation/collect.py" results panel ./joint 1
