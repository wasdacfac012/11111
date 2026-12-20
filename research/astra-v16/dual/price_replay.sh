#!/usr/bin/env bash
# Offline only. From the directory containing walk.cpp.
set -eu
if [ "$#" -lt 2 ]; then echo 'usage: bash price_replay.sh S03-24.in new_directory [V15_clock.cpp V11_AstraJoint.cpp]' >&2; exit 2; fi
input=$1
out=$2
mkdir "$out"
seed=seed24
if [ "$#" -eq 4 ]; then
  cp "$4" "$out/AstraJoint.cpp"
  python3 - "$3" "$out/seed.cpp" <<'PY'
import pathlib,sys
s=pathlib.Path(sys.argv[1]).read_text().replace('../../old/AstraJoint.cpp','AstraJoint.cpp')
assert s.count('weights(prices,m);')==2
s=s.replace('weights(prices,m);','''weights(prices,m);
        {ofstream mat(string(argv[7])+".cost");
         for(int i=0;i<n;++i)for(int j=0;j<n;++j)mat<<(-m.u[i]-m.v[j]-m.w[i][j])<<" ";
         ofstream out(argv[7]);
         for(int i=0;i<n;++i)out<<(-m.u[i]-m.v[i])<<endl;}
''')
pathlib.Path(sys.argv[2]).write_text(s)
PY
  g++ -std=c++17 -O3 -march=native "$out/seed.cpp" -o "$out/seed"
  seed="$out/seed24"
  "$out/seed" S03-24.anchor 112 1000000 800 30 12 "$seed" < "$input"
fi
g++ -std=c++17 -O3 -march=native walk.cpp -o "$out/fit"
"$out/fit" S03-24.anchor 5100 8 50 "$seed" "$out/first.prices" < "$input"
cp "$seed.cost" "$out/first.prices.cost"
"$out/fit" S03-24.anchor 1700 9 60 "$out/first.prices" "$out/S03-24.prices" < "$input"
sha256sum S03-24.prices "$out/S03-24.prices"
