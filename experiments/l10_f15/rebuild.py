import re
from pathlib import Path
def pack(s):
 s=re.sub(r'//[^\n]*','',s)
 # 固定内部标识符的映射，保持归档版本可复现。
 tab={'Clock': 'xa', 'Item': 'xb', 'Label': 'xc', 'Pick': 'xd', 'Prefix': 'xe', 'Reader': 'xf', 'Record': 'xg', 'State': 'xh', 'Trace': 'xi', 'Weight': 'xj', 'anchors': 'xk', 'anneal': 'xl', 'auctions': 'xm', 'award': 'xn', 'bandSearch': 'xo', 'bridge': 'xp', 'bundles': 'xq', 'carry': 'xr', 'chain': 'xs', 'chance': 'xt', 'chosen': 'xu', 'contract': 'xv', 'cost': 'xw', 'cover': 'xx', 'cycle': 'xy', 'delta': 'xz', 'depth': 'xA', 'doneDP': 'xB', 'drift': 'xC', 'enumerate': 'xD', 'exactLayers': 'xE', 'finish': 'xF', 'flex': 'xG', 'focus': 'xH', 'frontier': 'xI', 'gain': 'xJ', 'greedy': 'xK', 'heatMove': 'xL', 'history': 'xM', 'hold': 'xN', 'info': 'xO', 'inherit': 'xP', 'initial': 'xQ', 'interleave': 'xR', 'inverse': 'xS', 'jitter': 'xT', 'knownLegal': 'xU', 'labels': 'xV', 'leftEnd': 'xW', 'legal': 'xX', 'load': 'xY', 'marginal': 'xZ', 'mark': 'ya', 'matching': 'yb', 'maxL': 'yc', 'maxR': 'yd', 'moves': 'ye', 'narrow': 'yf', 'nextJoin': 'yg', 'nextPaid': 'yh', 'noise': 'yi', 'pass': 'yj', 'propose': 'yk', 'range': 'yl', 'rankEdges': 'ym', 'rate': 'yo', 'readProblem': 'yp', 'ready': 'yq', 'rebuild': 'yr', 'reference': 'ys', 'remix': 'yt', 'repairFragments': 'yu', 'rightStart': 'yv', 'scale': 'yw', 'score': 'yx', 'search': 'yy', 'settled': 'yz', 'shift': 'yA', 'smallProblem': 'yB', 'sols': 'yC', 'solveNetwork': 'yD', 'spent': 'yE', 'start': 'yF', 'step': 'yG', 'submit': 'yH', 'temp': 'yI', 'turn': 'yJ', 'upperLog': 'yK', 'weak': 'yL', 'weight': 'yM'}
 s=re.sub(r'\b\w+\b',lambda m:tab.get(m.group(),m.group()),s)
 lines=[]
 for l in s.splitlines():
  l=l.strip()
  if not l:continue
  if not l.startswith('#'):
   l=re.sub(r' *([{}(),;\[\]=<>+*/]) *',r'\1',l)
  if lines and not lines[-1].startswith('#') and not l.startswith('#') and len(lines[-1])+len(l)<142 and lines[-1][-1] in ';{}':lines[-1]+=l
  else: lines.append(l)
 s='\n'.join(lines)+'\n'
 for k,v in [('kA','double'),('kB','return')]:
  assert not re.search(r'\b'+k+r'\b',s)
  s=re.sub(r'\b'+v+r'\b',k,s)
  s=s.replace('using namespace std;', '#define '+k+' '+v+'\nusing namespace std;')
 print(len(s),len(s)+s.count('\n'))
 return s

if __name__=='__main__':
 root=Path(__file__).resolve().parent
 out=pack((root/'F15_annotated.cpp').read_text())
 if out.encode()!=(root/'AstraL10F15.cpp').read_bytes():
  raise SystemExit('与归档短版不一致')
 print('短版源码逐字节一致')
