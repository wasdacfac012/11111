#!/bin/bash
set -eu
cd "$(dirname "$0")/../.."
sha256sum -c validation/G/frozen.sha256
cmp validation/G/inputs.sha256 ../scratch/gtrial/inputs.sha256
python3 -B validation/paired.py ../scratch/gtrial ../scratch/Astra_research/reproduce/local_scorer ../scratch/v16e/exact ../scratch/v17/standalone validation/G/results ordinary,stressG 0,1,2 > ../scratch/gtrial.log 2>&1
cp ../scratch/gtrial.log validation/G/paired.log
taskset -c 0,1,2 python3 -B validation/collect.py validation/G/results ../scratch/gtrial ../scratch/joint 3 >validation/G/upper.log
