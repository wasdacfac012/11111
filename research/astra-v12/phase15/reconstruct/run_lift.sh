#!/bin/bash
cd "$(dirname "$0")"
ulimit -v 262144
mkdir -p proof
for i in 05 12 18 22;do 
 echo "S03-$i"; t=850
 timeout 145s taskset -c 7 ./lift ../bench/dev/r1/S03-$i.fused.out 13000000 $t 125 proof/S03-$i.nums < ../s03/S03-$i.in 2>proof/S03-$i.log >proof/S03-$i.out || echo "failed $?"
 cat proof/S03-$i.log proof/S03-$i.out
done
