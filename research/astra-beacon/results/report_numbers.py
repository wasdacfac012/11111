import csv,collections
from pathlib import Path
p=Path('final')
d=list(csv.DictReader((p/'audited_runs.csv').open()))
g=list(csv.DictReader((p/'totals.csv').open()))
v=list(csv.DictReader((p/'paired_totals.csv').open()))
def get(f,**ab):return next(x for x in f if all(x[k]==a for k,a in ab.items()))
P={'ordinary':'基线普通 25','narrow':'基线窄链 12','beacon_ordinary':'融合普通 25','beacon_narrow':'融合窄链 12'}
print('\n## 6. 正式协议与结果\n')
print('分别冻结源、二进制及脚本后以不同盐抽样普通 25 和定向窄链 12；融合复验再各抽一套独立输入。定向组 19–500 任务，已知链覆盖最多 2–5（实际求解只读题面做判定），含全窗、宽窗、等费及极紧预算。四个工作者固定同题逻辑核，四个样本组均两轮，同题同种子 15076213 / 21845899，第二轮反向；种子和运行次序未解耦。外墙钟 4.30 秒及 RLIMIT_AS 256 MiB，评测在时钟之外。全部失败定义为零分。Tide 保留现成 4.05 秒内部上限，其余入口上限 4.14 秒。')
print(f'\n{sum(x["status"]=="OK" for x in d)}/{len(d)} 次通过原评分器及独立整数费用、窗口、前驱、Decimal 分数复审。最慢 {max(float(x["wall"]) for x in d):.6f} 秒；记录峰 RSS {max(int(x["rss_kib"]) for x in d):,} KiB。')
print('\n|组别|程序|轮一|轮二|平均总分|程序证书标记（两轮合计）|\n|---|---|---:|---:|---:|---:|')
for x in g:print(f"|{P[x['suite']]}|{x['arm']}|{float(x['r1']):.6f}|{float(x['r2']):.6f}|{float(x['avg']):.6f}|{x['proof_labels']}|")
print('\n|组别|候选对基线|平均差|轮一 / 轮二|胜 / 平 / 负|\n|---|---|---:|---:|---:|')
for x in v:
 print(f"|{P[x['suite']]}|{x['variant']} vs {x['control']}|{float(x['diff']):+.6f}|{float(x['r1']):+.6f} / {float(x['r2']):+.6f}|{x['wins']} / {x['ties']} / {x['losses']}|")
print('\n不跨不同盐比较总分。逐题和每次运行的确切小数、输入与输出哈希、每阶段日志见 results。盲测结构组与官方测试的相关性未知。')
codes={}
for s in P:
 R=[x for x in d if x['suite']==s and x['arm'] in ('beacon','tide')]
 h=collections.Counter(x.get('solver_mode') for x in R)
 G={}
 for x in d:
  if x['suite']==s and x['arm']=='f15':G[x['case'],x['round']]=float(x['score'])
 dd=collections.defaultdict(float)
 for x in R:
  dd[x.get('solver_mode')]+=(float(x['score'])-G[x['case'],x['round']])/2
 component=[]
 for x in R:
  try:a=float(x['solver_f15_anchor'])
  except (KeyError,ValueError):continue
  if a>=0:component.append(float(x['score'])-a)
 if R:codes[s]=(h,dict(dd),component)
print('\n### 机制归因')
for s,(h,dd,c) in codes.items():
 print(f"\n- {P[s]}：执行次数 {', '.join(f'{k} {v}' for k,v in sorted(h.items()))}；分路径相对全时 F15 的每轮折算差 {', '.join(f'{k} {v:+.6f}'for k,v in sorted(dd.items()))}。" 
      +(f" 记录同次 F15 路线的 {len(c)} 次里，有 {sum(v>1e-8 for v in c)} 次在此路线之上再增分，总提升 {sum(c):+.6f}（两轮合计；未进入 F15 阶段的证书路径不计入）。" if c else ''))
print('\n当宽图跳过窄链搜索时，任何微小差异也可能来自时钟、解析和初始化。sterile 避免了直接把基线不同当成新链模块收益。')
