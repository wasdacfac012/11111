"""用个人逐点分数检验两版求解器的分差。只读本机文件，不写入仓库。"""
from pathlib import Path
import csv
import sys
from statistics import correlation, mean
from math import sqrt

def load(path):
    with path.open() as f:
        data=list(csv.DictReader(f))
    if len(data)!=75 or any(x['valid']!='1' for x in data):
        raise ValueError('需要 25 例的三种子完整合法记录')
    by_case=[]
    for i in range(1,26):
        sample=[r for r in data if int(r['case'])==i]
        if {int(r['seed']) for r in sample}!={20261208,4018813,7388503} or len(sample)!=3:
            raise ValueError('用例种子不匹配')
        by_case.append(mean(float(r['points']) for r in sample))
    return by_case

def describe(label,local,actual):
    errors=[a-b for a,b in zip(local,actual)]
    r=correlation(local,actual) if len(set(local))>1 and len(set(actual))>1 else float('nan')
    print(label, '平均绝对误差 %.5f'%mean(map(abs,errors)),
          '均方根误差 %.5f'%sqrt(mean(x*x for x in errors)), '相关系数 %.5f'%r)

def pair(a,b):
    return [v-u for u,v in zip(a,b)]

def main():
    root=Path(__file__).resolve().parent
    with open(sys.argv[1],encoding='utf-8-sig') as f:
        reports=sorted(csv.DictReader(f),key=lambda row:int(row['point']))
    if [int(row['point']) for row in reports]!=list(range(1,26)):
        raise ValueError('需提供从 1 到 25 的逐点分数')
    for d in (root.parent/'calibrated',root):
        print(d.name)
        a,b=sys.argv[2:4]
        actual=[[float(row[k]) for row in reports] for k in (a,b)]
        local=[load(d/(k+'.csv')) for k in (a,b)]
        for name,x,y in zip((a,b),local,actual):
            describe(name,x,y)
        dx,dy=pair(*local),pair(*actual)
        describe('版本分差',dx,dy)
        print('逐点差值之和，模拟 %.5f，记录 %.5f'%(sum(dx),sum(dy)))
        print('同方向点数，排除记录中平分的点',sum(x*y>0 for x,y in zip(dx,dy)),'/',sum(y!=0 for y in dy))

if __name__=='__main__':
    main()
