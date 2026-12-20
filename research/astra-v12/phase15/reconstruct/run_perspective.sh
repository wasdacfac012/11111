#!/bin/bash
cd "$(dirname "$0")"
taskset -c 7 python3 perspective_make.py
taskset -c 7 g++ -std=c++17 -O3 -march=native perspective.cpp -o perspective || exit 1
taskset -c 7 python3 -B adapt_check.py perspective small >perspective_check.log || exit 1
ulimit -v 262144
mkdir -p persp
for i in 22 12 05 18;do
 echo "S03-$i"
 timeout 145s taskset -c 7 ./perspective ../bench/dev/r1/S03-$i.fused.out 13000000 875 125 persp/S03-$i.nums < ../s03/S03-$i.in 2>persp/S03-$i.log >persp/S03-$i.out || echo "failed $?"
 cat persp/S03-$i.log persp/S03-$i.out
done
