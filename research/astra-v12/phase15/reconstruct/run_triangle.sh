#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
taskset -c 7 python3 triangle_make.py
taskset -c 7 g++ -std=c++17 -O3 -march=native triangle.cpp -o triangle || exit 1
taskset -c 7 python3 -B adapt_check.py triangle small >triangle_check.log || exit 1
ulimit -v 262144
mkdir -p triproof
for i in 22 12 05 18;do
 echo "S03-$i"
 timeout 145s taskset -c 7 ./triangle ../bench/dev/r1/S03-$i.fused.out 15000000 825 125 triproof/S03-$i.nums < ../s03/S03-$i.in 2>triproof/S03-$i.log >triproof/S03-$i.out || echo "failed $?"
 cat triproof/S03-$i.log triproof/S03-$i.out
done
