#!/usr/bin/env bash
set -eu
dir=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$dir/../.." && pwd)
data=$(bash "$repo/experiments/l10_build/prepare.sh")
cd "$data/work"
echo "$PWD"
g++ -std=c++23 -O2 local_scorer.cpp -o scorer
python3 "$dir/recheck.py"
if [ "${1:-}" = run ]; then
 for version in F13 F14; do
  cp "$dir/AstraL10$version.cpp" "$version.cpp"
  sed 's/int main(){using namespace routing;/int main(int argc,char**argv){using namespace routing;if(argc>1)cM=atoll(argv[1]);/' "$version.cpp" >"bench_$version.cpp"
  bash compile.sh "$version"
  python3 run.py "$version" > "$version.log"
 done
 python3 - <<'PY'
from table import *
b=read("F13",True)
c=read("F14",True)
for g in groups:
 a=sums(b,g)
 v=sums(c,g)
 print(g, *a, *v, "mean difference", (sum(v)-sum(a))/3)
PY
fi
