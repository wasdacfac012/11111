#!/usr/bin/env bash
# Provide a fresh destination and the S03-11 input. Run in this directory.
set -eu
out=$1
input=$2
mkdir "$out"
g++ -std=c++17 -O3 -march=native ../walk.cpp -o "$out/train"
ulimit -v 262144
"$out/train" S03-11.anchor 7000 8 45 seed11 "$out/raw" < "$input"
cp seed11 "$out/balanced"
python3 - "$out/balanced.cost" <<'PY'
import pathlib,sys
n=len(pathlib.Path('seed11').read_text().split())
z=list(map(int,pathlib.Path('seed11.cost').read_text().split()))
assert len(z)==n*n
for j in range(n):
    for i in sorted(range(n),key=lambda i:z[n*i+j])[:4]:
        z[n*i+j]-=10000000000
pathlib.Path(sys.argv[1]).write_text(' '.join(map(str,z)))
PY
"$out/train" S03-11.anchor 7000 16 32 "$out/balanced" "$out/phase_b" < "$input"
cp "$out/balanced.cost" "$out/phase_b.cost"
"$out/train" S03-11.anchor 3400 15 44 "$out/phase_b" "$out/phase_c" < "$input"
