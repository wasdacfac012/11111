#!/bin/bash
set -u
cd "$(dirname "$0")/.."
for input in dev/inputs/*.in; do
  case=$(basename "$input" .in); out="fusion_dev/$case.out"
  timeout 4.3s bin/fusion 3.85 15076213 < "$input" > "$out" 2> "fusion_dev/$case.log"; st=$?
  if [[ $st == 0 ]]; then result=$(bin/scorer "$input" "$out" | tail -1); else result="points: 0"; fi
  printf '%s,%s,%s,%s\n' "$case" "$st" "$result" "$(tail -1 fusion_dev/$case.log)"
done
