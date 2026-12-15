"""只读逐点回传数据，按不同模拟假设统计分差，输入和统计不自动上传。"""
import csv
from decimal import Decimal
from pathlib import Path
import sys

def parse(file, names):
    with open(file,encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        if any(name not in reader.fieldnames for name in ['point']+names):
            raise ValueError('表头必须含 point 和命令行指定的版本名')
        rows=sorted(reader,key=lambda r:int(r['point']))
    if [int(r['point']) for r in rows]!=list(range(1,26)):
        raise ValueError('需要编号 1 至 25 各一次')
    values=[[Decimal(r[name]) for r in rows] for name in names]
    if any(not x.is_finite() or not 0<=x<=100 for v in values for x in v):
        raise ValueError('单点分数范围错误')
    return values

def main():
    if len(sys.argv)<4:
        raise SystemExit('用法 python3 response.py records.csv 基准版本名 对照版本名 [另一版本名 ...]')
    tags=sys.argv[2:]
    base,*others=parse(sys.argv[1],tags)
    root=Path(__file__).resolve().parent
    print(tags[0], '回传合计',f'{sum(base):.5f}')
    for tag,data in zip(tags[1:],others):
        diff=[a-b for a,b in zip(data,base)]
        print(tag,'回传合计',f'{sum(data):.5f}','分差',f'{sum(diff):+.5f}',
              '升/平/降',sum(x>0 for x in diff),diff.count(0),sum(x<0 for x in diff))
        leaders=sorted(range(25),key=lambda i:abs(diff[i]),reverse=True)[:3]
        print('绝对分差最大的三项',*(f'{i+1:02}({diff[i]:+.4f})' for i in leaders))
        for folder in ('personal','calibrated','contrast'):
            with (root/folder/'profiles.csv').open() as f:
                groups={}
                for row in csv.DictReader(f):
                    key=row['family']
                    if row.get('condition','standard')!='standard':
                        key+='/'+row['condition']
                    groups.setdefault(key,[]).append(diff[int(row['point'])-1])
                if sum(sum(v) for v in groups.values())!=sum(diff):
                    raise ValueError('分组与总分不一致')
                print(folder,'按假设类别统计',*(f'{k}({len(v)}) {sum(v):+.4f}' for k,v in groups.items()))
    print('结构归类来自模拟假设，分差来自回传，均不作为本地晋级依据。')

if __name__=='__main__':
    main()
