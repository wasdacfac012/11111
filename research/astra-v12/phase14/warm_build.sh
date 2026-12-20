#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p phase14/bin
# Derived copies are deliberately kept and hashed with the frozen source.
python - <<'PY'
from pathlib import Path
s=Path('phase13/AstraChainResource.cpp').read_text()
a='int main(int argc,char**argv){try{return astra_chain::run'
assert s.count(a)==1
p=Path('phase14/warm_chain_core.hpp')
v=s.replace(a,'int astra13_entry(int argc,char**argv){try{return astra_chain::run')
assert p.read_text()==v,"V13-derived core changed"
PY
python phase14/warm_make_v10.py
g++ -O3 -std=c++17 -march=native phase14/warm_chain_probe.cpp -o phase14/bin/warm_chain_probe_frozen
g++ -O2 -std=c++17 -pipe phase14/warm_v10.cpp -o phase14/bin/warm_v10_frozen
g++ -O3 -std=c++17 -march=native phase14/warm_rolling_frozen.cpp -o phase14/bin/warm_rolling_frozen
g++ -O3 -std=c++17 -march=native phase14/warm_portfolio.cpp -o phase14/bin/warm_portfolio_frozen
