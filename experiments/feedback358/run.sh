#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export SUITE=fixed
for solver in AstraN87.cpp AstraN358.cpp; do
  if [[ ! -f "$solver" && -f "../../$solver" ]]; then cp "../../$solver" "$solver"; fi
done
g++ -std=c++17 -O3 local_scorer.cpp -o local_scorer
if [ ! -d validation ]; then
  if [ -f inputs.zip ]; then
    python3 -m zipfile -e inputs.zip .
  else
    OPENBLAS_NUM_THREADS=1 python3 rebuild.py
  fi
fi
sha256sum --quiet -c fixed.sha256
if [ ! -f inputs.zip ]; then
  python3 -m zipfile -c inputs.zip validation
fi
python3 audit_inputs.py
if [ "${1:-}" = "--check" ]; then
  python3 recheck.py N87 N358
  exit
fi
dest=$(mktemp -d ./run-XXXXXXXX)
python3 bench.py AstraN87.cpp "$dest/N87"
if [ "${1:-}" = "--all" ]; then
  python3 bench.py AstraN358.cpp "$dest/N358" "$dest/N87"
elif [ "$#" -eq 1 ]; then
  python3 bench.py "$1" "$dest/candidate" "$dest/N87"
fi
