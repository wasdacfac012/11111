#!/bin/bash
cd "$(dirname "$0")"
taskset -c 7 python3 adapt_make.py
taskset -c 7 g++ -std=c++17 -O3 -march=native adapt.cpp -o adapt || exit 1
taskset -c 7 python3 -B adapt_check.py adapt small >adapt_check.log || exit 1
ulimit -v 262144
mkdir -p adaptive
for i in 22 12 05 18;do
 echo "S03-$i"
 timeout 145s taskset -c 7 ./adapt ../bench/dev/r1/S03-$i.fused.out 13000000 900 125 adaptive/S03-$i.nums < ../s03/S03-$i.in 2>adaptive/S03-$i.log >adaptive/S03-$i.out || echo "failed $?"
 cat adaptive/S03-$i.log adaptive/S03-$i.out
done
