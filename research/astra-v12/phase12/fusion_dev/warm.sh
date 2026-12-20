#!/bin/bash
set -u
cd "$(dirname "$0")/.."
for case in D1-01 D1-02 D1-03 D1-04 D1-05 D1-07 D1-12 D1-13 D2-01 D2-03 D2-05; do
 input=dev/inputs/$case.in; [[ -f $input ]] || continue
 branch=$(bin/classify < "$input" | awk '{print $1}')
 [[ -x bin/$branch ]] || branch=m04
 a=fusion_dev/$case.seed.out; b=fusion_dev/$case.warm.out; c=fusion_dev/$case.long.out
 timeout 2.2s bin/$branch auto 1.85 15076213 2.35 < "$input" > "$a" 2> /dev/null; s1=$?
 p1=$(bin/scorer "$input" "$a" | tail -1)
 timeout 2.2s bin/fusion 1.90 15076213 "$a" < "$input" > "$b" 2> "fusion_dev/$case.warm.log"; s2=$?
 p2=$(bin/scorer "$input" "$b" | tail -1)
 timeout 4.3s bin/$branch auto 4.03 15076213 2.35 < "$input" > "$c" 2> /dev/null; s3=$?
 p3=$(bin/scorer "$input" "$c" | tail -1)
 printf '%s,%s,%s,%s,%s,%s,%s,%s\n' "$case" "$branch" "$s1" "$p1" "$s2" "$p2" "$s3" "$p3"
done
