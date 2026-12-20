#!/bin/bash
cd "$(dirname "$0")"/../..
ulimit -v 262144
for i in 05 12 18 22; do
  for p in 10000000 16000000 22000000; do
   echo "$i $p"
   timeout 12s taskset -c 7 phase15/exact/clock5 phase15/bench/dev/r1/S03-$i.fused.out 60 "$p" 160 6.5 10 <phase15/s03/S03-$i.in || echo "failed $?"
  done
done
