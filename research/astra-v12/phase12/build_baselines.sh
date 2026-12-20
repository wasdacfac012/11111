#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p bin
g++ -std=c++17 -O3 -march=native -ffast-math -DASTRA_PART=1 ../old/Astra_V11.cpp -o bin/flat
g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -ffp-contract=fast -DASTRA_PART=2 ../old/Astra_V11.cpp -o bin/free
g++ -std=c++17 -O3 -DFINAL_BUILD -DASTRA_PART=3 ../old/Astra_V11.cpp -o bin/lattice
g++ -std=c++17 -O3 -march=native -DASTRA_PART=4 ../old/Astra_V11.cpp -o bin/tight
python build_m04.py
g++ -std=c++20 -O2 -pipe baseline_M04_instrumented.cpp -o bin/m04
g++ -std=c++20 -O2 -pipe baseline_V10_instrumented.cpp -o bin/v10repo
g++ -std=c++17 -O2 local_scorer.cpp -o bin/scorer
g++ -std=c++17 -O3 baseline_classify.cpp -o bin/classify
