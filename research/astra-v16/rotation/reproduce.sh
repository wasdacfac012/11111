#!/usr/bin/env bash
# Run inside the delivered tree. Requires g++, python3, numpy, taskset.
set -euo pipefail
sourceDir="$(cd "$(dirname "$0")" && pwd)"
workdir="$(realpath -m "$1")"
core="${2:-3}"
mkdir -p "$workdir"
cd "$sourceDir"
sha256sum -c frozen.sha256
cd "$workdir"
python3 -B "$sourceDir/build_trial.py" generated.cpp
cmp generated.cpp "$sourceDir/WeightTrial.cpp"
flags=(-std=c++17 -O3 -march=native)
g++ "${flags[@]}" "$sourceDir/../validation/local_scorer.cpp" -o local_scorer
g++ "${flags[@]}" "$sourceDir/../validation/AstraJoint.cpp" -o joint
g++ "${flags[@]}" "$sourceDir/../v16a/Astra_V16a.cpp" -o baseline
g++ "${flags[@]}" generated.cpp -o trial
OPENBLAS_NUM_THREADS=1 python3 -B "$sourceDir/make_cases.py" .
OPENBLAS_NUM_THREADS=1 python3 -B "$sourceDir/focus.py" .
cmp dev/inputs.sha256 "$sourceDir/dev.sha256"
cmp bench/inputs.sha256 "$sourceDir/inputs.sha256"
taskset -c "$core" python3 -B "$sourceDir/paired_trial.py" bench ./local_scorer ./baseline ./trial results ordinary,structure,budget "$core"
taskset -c "$core" python3 -B "$sourceDir/../validation/collect.py" results bench ./joint 1
