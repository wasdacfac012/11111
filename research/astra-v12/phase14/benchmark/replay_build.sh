#!/usr/bin/env bash
# Build dependencies in a relocated extracted research tree (not the original freeze).
set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p phase13/bin
# V12/V13 mixed reference: same flags and source paths relative to phase12.
(
 cd phase12
 g++ -std=c++17 -O3 -march=native -ffast-math -DASTRA_PART=1 ../old/Astra_V11.cpp -o ../phase13/bin/flat
 g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -ffp-contract=fast -DASTRA_PART=2 ../old/Astra_V11.cpp -o ../phase13/bin/free
 g++ -std=c++17 -O3 -DFINAL_BUILD -DASTRA_PART=3 ../old/Astra_V11.cpp -o ../phase13/bin/lattice
 g++ -std=c++17 -O3 -march=native -DASTRA_PART=4 ../old/Astra_V11.cpp -o ../phase13/bin/tight
 g++ -std=c++20 -O2 -pipe baseline_V10_instrumented.cpp -o ../phase13/bin/v10repo
 g++ -std=c++17 -O2 local_scorer.cpp -o ../phase13/bin/scorer
 g++ -std=c++17 -O3 baseline_classify.cpp -o ../phase13/bin/classify
)
g++ -std=c++17 -O3 -march=native phase13/AstraChainResource.cpp -o phase13/bin/chain_resource_frozen
bash phase14/warm_build.sh
# Rolling frozen binary was copied from the original AstraRolling.cpp entry.
# The C++ source bytes are frozen, but __FILE__ can affect binary hashes.
# Compile with the original filename in a temporary isolated source tree.
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
mkdir -p "$stage/old" "$stage/phase14"
cp old/AstraJoint.cpp "$stage/old/"
cp phase14/warm_rolling_frozen.cpp "$stage/phase14/AstraRolling.cpp"
(cd "$stage"; g++ -std=c++17 -O3 -march=native phase14/AstraRolling.cpp -o rolling_rebuilt)
cp "$stage/rolling_rebuilt" phase14/bin/warm_rolling_frozen
g++ --version | head -1
