"""用本机 CSV 对照 N87 和 N358 的回传分数。"""
import csv,sys,statistics
from decimal import Decimal as D
from pathlib import Path

def read(path):
    with open(path,encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def scores(path):
    rows=read(path)
    data={(int(r['case']),int(r['seed'])):D(r['points'])for r in rows}
    assert len(data)==len(rows)==75 and all(int(r['valid'])==1 and float(r['wall'])<5 for r in rows)
    return [statistics.mean(data[i,s]for s in (20261208,4018813,7388503))for i in range(1,26)]

def delta(a,b):
    return [x-y for x,y in zip(a,b)]

def measure(x,y):
    return statistics.mean(map(abs,delta(x,y)))

def analyze(source,destination):
    rows=read(source)
    assert [int(r['point'])for r in rows]==list(range(1,26))
    ref=[D(r['N87']) for r in rows]
    cpp20=[D(r['N358_20']) for r in rows]
    cpp23=[D(r['N358_23']) for r in rows]
    for values in (ref,cpp20,cpp23):
        print('逐点先取三位小数再相加',sum(x.quantize(D('.001'))for x in values))
    avg=[(x+y)/2 for x,y in zip(cpp20,cpp23)]
    gap=delta(avg,ref)
    report=[list(range(1,26)),ref,cpp20,cpp23,avg,gap]
    names=['编号','N87线上','N358线上C++20','N358线上C++23','N358线上均值','线上分差']
    metrics=[]
    for title,folder in [('上一版',Path('previous')),('本版',Path('.'))]:
        a,b=scores(folder/'N87.csv'),scores(folder/'N358.csv')
        g=delta(b,a)
        report.extend([a,b,g,delta(g,gap)])
        names.extend([title+k for k in ('N87均值','N358均值','分差','分差减线上分差')])
        metrics.append((measure(a,ref),measure(b,avg),measure(g,gap),sum(g)))
        print(title, 'N87、N358、分差的逐点平均绝对误差及模拟总分差',*[f'{v:.6f}'for v in metrics[-1]])
    if destination:
        with open(destination,'w',encoding='utf-8-sig',newline='')as f:
            w=csv.writer(f)
            w.writerow(names)
            for k,*values in zip(*report):
                w.writerow([k]+[f'{x:.10f}' for x in values])
    return metrics

if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('用法 python3 compare.py 回传记录.csv 对照表.csv')
    analyze(*sys.argv[1:])
