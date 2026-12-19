#!/usr/bin/env bash
set -euo pipefail
repo="$(cd "$(dirname "$0")/../.." && pwd)"
src="$(realpath "${1:-$repo/AstraL10F14B.cpp}")"
dir="$(bash "$repo/experiments/l10_build/prepare.sh")"
cd "$dir/work"
echo "$PWD"
sha256sum "$src"
python3 - "$src" <<'PY'
from pathlib import Path
import sys
source = Path(sys.argv[1]).read_text()
entry = 'int main(){using namespace routing;'
if source.count(entry) != 1:
    raise SystemExit('无法识别 main，未生成测试版')
Path('bench.cpp').write_text(source.replace(entry,
    'int main(int argc,char** argv){using namespace routing;if(argc>1)cM=strtoull(argv[1],nullptr,10);'))
PY
g++ -std=c++23 -O2 local_scorer.cpp -o scorer
g++ -std=c++23 -O2 bench.cpp -o bench
python3 run.py bench
python3 - <<'PY'
from pathlib import Path
import json
from decimal import Decimal
import run
for group in run.groups:
    totals = []
    for seed in run.seeds:
        total = Decimal(0)
        for i in range(1, 26):
            uid = f'{group}-{i:02d}_{seed}'
            row = json.loads(Path(f'records/bench/{uid}.json').read_text(), parse_float=Decimal)
            if row['id'] != uid or row['code'] or not row['valid'] or row['seconds'] > 5:
                raise SystemExit(f'{uid} 失败，请检查记录')
            total += row['points']
        totals.append(total)
    print(group, '75/75', *(f'{t:.6f}' for t in totals), f'均值 {sum(totals)/len(totals):.6f}')
PY
