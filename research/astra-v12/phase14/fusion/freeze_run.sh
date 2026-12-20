#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
sha256sum -c phase14/warm_frozen.sha256
python phase14/fusion/generate.py commit
args=()
for p in phase14/{fused_make.py,fused.cpp,AstraTide.cpp,AstraPrice.cpp,price_main.inc,build_tide.py,warm_single.cpp,warm_portfolio.cpp,warm_chain_probe.cpp,warm_chain_core.hpp,warm_v10.cpp,warm_make_v10.py,warm_rolling_frozen.cpp,warm_build.sh,warm_frozen.sha256} phase12/{stage_wrapper.cpp,pareto_envelope.hpp,baseline_V10_instrumented.cpp,baseline_classify.cpp} old/{AstraJoint.cpp,Astra_V11.cpp} phase13/{baseline_V47_cxx17.cpp,AstraChainResource.cpp}; do args+=(--source "$p"); done
for p in phase14/bin/{warm_chain_probe_frozen,warm_v10_frozen,warm_rolling_frozen} phase13/bin/{classify,flat,free,lattice,tight}; do args+=(--binary "$p"); done
taskset -c 0,1,4,5 python phase14/fusion/harness.py freeze --dest phase14/fusion/freeze.json --workers 4 --candidate './phase14/bin/fused {limit} {seed}' "${args[@]}"
taskset -c 0,1,4,5 python phase14/fusion/generate.py blind --dest phase14/fusion/blind --freeze phase14/fusion/freeze.json
taskset -c 0,1,4,5 python phase14/fusion/harness.py check-witnesses --data phase14/fusion/blind
taskset -c 0,1,4,5 python phase14/fusion/harness.py bench --workers 4 --data phase14/fusion/blind --dest phase14/fusion/formal --freeze phase14/fusion/freeze.json
