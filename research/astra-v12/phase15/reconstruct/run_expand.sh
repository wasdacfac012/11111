#!/bin/bash
set -ueo pipefail
cd "$(dirname "$0")"
taskset -c 7 g++ -std=c++17 -O3 -march=native expand.cpp -o expand
ulimit -v 262144
mkdir -p expandproof
for i in 24 11 08 14 21 01;do
 echo "S03-$i"
 timeout 165s taskset -c 7 ./expand ../bench/dev/r1/S03-$i.fused.out 1000000 720 150 expandproof/S03-$i.nums < ../s03/S03-$i.in 2>expandproof/S03-$i.log >expandproof/S03-$i.out || echo "failed $?"
 cat expandproof/S03-$i.log expandproof/S03-$i.out
done
