#!/bin/bash
set -eu
cd "$(dirname "$0")/../.."
sha256sum -c validation/E/frozen.sha256
cmp validation/E/inputs.sha256 ../scratch/etrial/inputs.sha256
python3 -B validation/paired.py ../scratch/etrial ../scratch/Astra_research/reproduce/local_scorer ../scratch/v15 ../scratch/v16e/exact validation/E/results ordinary,stressE 0,1,2 > ../scratch/etrial.log 2>&1
cp ../scratch/etrial.log validation/E/paired.log
taskset -c 0,1,2 python3 -B validation/collect.py validation/E/results ../scratch/etrial ../scratch/joint 3 >validation/E/upper.log
