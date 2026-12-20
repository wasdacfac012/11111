#!/bin/bash
set -u
cd "$(dirname "$0")/.."
for case in D1-01 D1-02 D1-03 D1-04 D1-05 D1-07 D1-12 D1-13 D2-01 D2-03 D2-05; do
 input=dev/inputs/$case.in; [[ -f $input ]] || continue
 branch=$(bin/classify < "$input" | awk '{print $1}')
 [[ -x bin/$branch ]] || branch=m04
 a=fusion_dev/$case.seed.out; b=fusion_dev/$case.seed2.out; c=fusion_dev/$case.recomb.out
 # The first seed is re-generated here; no stale answer used for this experiment.
 timeout 2.05s bin/$branch auto 1.70 15076213 2.35 < "$input" > "$a" 2> /dev/null; s1=$?
 p1=$(bin/scorer "$input" "$a" | tail -1)
 timeout 2.05s bin/$branch auto 1.70 21845899 2.35 < "$input" > "$b" 2> /dev/null; s2=$?
 p2=$(bin/scorer "$input" "$b" | tail -1)
 timeout 0.55s bin/recombine 0.36 "$a" "$b" < "$input" > "$c" 2> "fusion_dev/$case.recomb.log"; s3=$?
 p3=$(bin/scorer "$input" "$c" | tail -1)
 printf '%s,%s,%s,%s,%s,%s,%s,%s,%s\n' "$case" "$branch" "$s1" "$p1" "$s2" "$p2" "$s3" "$p3" "$(tail -1 fusion_dev/$case.recomb.log)"
done
