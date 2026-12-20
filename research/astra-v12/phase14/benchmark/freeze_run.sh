#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
sha256sum -c phase14/warm_frozen.sha256
args=()
for p in phase14/{warm_portfolio.cpp,warm_chain_probe.cpp,warm_chain_core.hpp,warm_v10.cpp,warm_make_v10.py,warm_rolling_frozen.cpp,warm_build.sh,warm_frozen.sha256} phase12/{stage_wrapper.cpp,pareto_envelope.hpp,baseline_V10_instrumented.cpp,baseline_classify.cpp} old/{AstraJoint.cpp,Astra_V11.cpp} phase13/{baseline_V47_cxx17.cpp,AstraChainResource.cpp}; do args+=(--source "$p"); done
for p in phase14/bin/{warm_chain_probe_frozen,warm_v10_frozen,warm_rolling_frozen} phase13/bin/{classify,flat,free,lattice,tight}; do args+=(--binary "$p"); done
taskset -c 6,7 python phase14/benchmark/harness.py freeze --dest phase14/benchmark/freeze.json --workers 2 --candidate './phase14/bin/warm_portfolio_frozen auto {limit} {seed}' "${args[@]}"
taskset -c 6,7 python phase14/benchmark/generate.py blind --dest phase14/benchmark/blind --freeze phase14/benchmark/freeze.json
taskset -c 6,7 python phase14/benchmark/harness.py check-witnesses --data phase14/benchmark/blind
