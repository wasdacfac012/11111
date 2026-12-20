#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p bin
REPO="$(cd ../.. && pwd)"
CXX="${CXX:-g++}"
for f in prefix primal macro gap blockgap prefix_cert; do
 case "$f" in
  prefix) s=astra_joint_prefix ;;
  primal) s=astra_primal ;;
  macro) s=astra_macro ;;
  gap) s=astra_gap ;;
  blockgap) s=astra_blockgap ;;
  prefix_cert) s=astra_joint_cert ;;
 esac
 "$CXX" -O3 -std=c++17 "src/$s.cpp" -o "bin/$f"
done
if [[ -f "$REPO/experiments/personal/local_scorer.cpp" ]]; then
 "$CXX" -O2 -std=c++17 "$REPO/experiments/personal/local_scorer.cpp" -o bin/scorer
elif [[ -f "tests/local_scorer.cpp" ]]; then
 "$CXX" -O2 -std=c++17 tests/local_scorer.cpp -o bin/scorer
fi
m04="${ASTRA_M04_SOURCE:-$REPO/jizhun.cpp}"
if [[ -f "$m04" ]] && [[ $(sha256sum "$m04" | cut -d' ' -f1) == 76c12e33b4befc467a2ff44a60c35101070c7d5c38ead1841d86ada43c7be81a ]]; then
 "$CXX" -O2 -std=c++23 "-DLEGACY_SOURCE=\"$(realpath "$m04")\"" src/m04_wrapper.cpp -o bin/m04
else
 echo "M04 comparator not built; set ASTRA_M04_SOURCE to the pinned original." >&2
fi
