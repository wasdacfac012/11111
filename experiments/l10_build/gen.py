from pathlib import Path as P
import re,sys,subprocess
from pack import pack
name=sys.argv[1]
s=P('l10_readable.cpp').read_text()
def rep(a,b):
 global s
 assert s.count(a)==1,(a,s.count(a))
 s=s.replace(a,b)
def splice(a,b,v):
 global s
 i=s.index(a);j=s.index(b,i);s=s[:i]+v+s[j:]
def area(start,end,fun):
 global s
 a=s.index(start);b=s.index(end,a)
 s=s[:a]+fun(s[a:b])+s[b:]
def install():
 P(name+'_readable.cpp').write_text(s)
 # Keep complete lines (including preprocessor directives); shorten common internal names.
 text=pack(s)
 common='initialize temperature penalty adjacent champion breadth visited amount runway packed verified initial latest priority reached active length modify first second allowed extend pending child remain prefix remain current label candidate prevJob targets reward reverse direction radius spare bound lengths layer reverse sweep position checkpoint release anytime selected beyond extend duplicate longest total steps turns realCost factor bitset inline_test changed frozen service partial update emit extend limitScore'.split()
 common+=re.findall(r'\bnw\d+\b',text)
 blocked=set(re.findall(r'\b\w+\b',text))
 it=(x+y for x in 'zyxvutsr' for y in 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz' if x+y not in blocked and x+y not in ['yn','y0','y1','tm','to','up','us','vs','va','va','st','or','do','if','tr','tz'])
 table={w:next(it) for w in sorted(set(common)-{'bitset','reverse','first','second','update','total','extend','length','initial','partial','realCost'}) if w in blocked}
 text=re.sub(r'\b\w+\b',lambda m:table.get(m.group(),m.group()),text)
 # Remove some newlines to fit CRLF clients as well.
 lines=text.splitlines()
 out=[lines[0]]
 for line in lines[1:]:
  if len(out[-1])+len(line)<=92 and not line.startswith('#') and not out[-1].startswith('#') and out[-1][-1] in ';{}' and line[0]!='}':out[-1]+=line
  else:out.append(line)
 text='\n'.join(out)+'\n'
 print(name,len(text.encode()),len(text.replace('\n','\r\n').encode()),flush=True)
 assert len(text.encode())<65536
 P(name+'.cpp').write_text(text)
 state=re.search(r'uint64_t (\w+)=20261208;',text)[1]
 P('bench_'+name+'.cpp').write_text(text.replace('int main(){','int main(int argc,char**argv){\nif(argc>1)routing::'+state+'=strtoull(argv[1],nullptr,10);'))
def changes():
 # Reuse both candidate layers. pos and cumulative token and price counts fit in 16/32 bits.
 rep('int pos[Max];\nLoad pref[Max];','''short pos[Max]{};
struct Prefix{
 int tok,fee;
 Load operator-(Prefix b) const{return {tok-b.tok,fee-b.fee};}
} pref[Max]{};
Tour()=default;''')
 rep('pref[k+1]=pref[k]+job[u];','pref[k+1]={pref[k].tok+int(job[u].tok),pref[k].fee+int(job[u].fee)};')
 rep('auto [a,b,c,d]=m;\nfor(int i=a;i<b;++i){','''auto [a,b,c,d]=m;
if(b==c){
 if(b-a<=d-b){
  for(int i=a;i<b;i++){
   int u=seq[i];
   if(i+d-b>Hi[u])return false;
   for(int v:post[u])if(unsigned(pos[v]-b)<unsigned(d-b))return false;
  }
  for(int i=b;i<d;i++)if(i-b+a<Lo[seq[i]])return false;
 }else{
  for(int i=b;i<d;i++){
   int u=seq[i];
   if(i-b+a<Lo[u])return false;
   for(int v:pre[u])if(unsigned(pos[v]-a)<unsigned(b-a))return false;
  }
  for(int i=a;i<b;i++)if(i+d-b>Hi[seq[i]])return false;
 }
 return true;
}
for(int i=a;i<b;++i){''')
 rep('Load left=pref[b]-pref[a],middle=pref[c]-pref[b],right=pref[d]-pref[c];\ndelta=flip(left,middle+right)+flip(middle,right);','''delta=flip(pref[b]-pref[a],pref[d]-pref[b]);
if(b!=c)delta+=flip(pref[c]-pref[b],pref[d]-pref[c]);''')
 rep('if(b==c) rotate(begin+a,begin+b,begin+d);','''if(b==c){
 int tmp[Max],*x=seq.data()+a;
 int l=b-a,h=d-b;
 if(l<=h){
  memcpy(tmp,x,l*sizeof(int));memmove(x,x+l,h*sizeof(int));memcpy(x+h,tmp,l*sizeof(int));
 }else{
  memcpy(tmp,x+l,h*sizeof(int));memmove(x+h,x,l*sizeof(int));memcpy(x,tmp,h*sizeof(int));
 }
}''')
 # The exact signed difference uses at most four edges with risk in [0,1000].
 rep('Link arc[Max][Max];','Link arc[Max][Max];\nint packed[Max][Max];')
 rep('arc[i][j].risk=input.number(true);','{auto& e=arc[i][j];e.risk=input.number(true);packed[i][j]=(e.gain<<13)+e.risk;}')
 splice('Link diff=arc[head][u]', 'double charge=delta*invB', '''I64 z=I64(packed[head][u])+packed[y][tail]-packed[head][x]-packed[v][tail];
if(b==c)z+=packed[v][x]-packed[y][u];
else{
 int f=seq[b],l=seq[c-1];
 z+=I64(packed[v][f])+packed[l][x]-packed[y][f]-packed[l][u];
}
Link diff{int((z+4096)>>13),int((z+4096)&8191)-4096};
''')
 rep('return arc[a][b].gain*slope-arc[a][b].risk*rho;', 'int e=packed[a][b];return (e>>13)*slope-(e&8191)*rho;')
 rep('double test(Move m,double nw3,Sol& trial,bool knownLegal=false) const{','double test(Move m,double nw3,Sol& trial,bool knownLegal=false,double draw=0,double temperature=0) const{')
 rep('int base=Q+value.arcs.gain;','if(draw)nw3=temperature*log(draw);\nint base=Q+value.arcs.gain;')
 rep('double cutoff=temp*log(roll());\nif(route.test(move,cutoff,trial)>cutoff) route.apply(move,trial);','if(route.test(move,-1e50,trial,false,roll(),temp)>-1e50)route.apply(move,trial);')
 area('if(draw)nw3=', 'trial={bill,value.arcs+diff};',lambda a:a.replace('return nw3;','return draw?-1e50:nw3;'))
 # Compact per-edge data scanned by both orientations of the four-cut search.
 rep('static int ban[Max][Max];','struct Weight{float c;int mark;double gap;};static Weight info[Max][Max];')
 rep('auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};','auto loss=[&](int u,int v){return info[u][v].gap;};')
 rep('static float cost[Max][Max];\nfor(int i=0;i<=n;i++)for(int j=0;j<=n;j++)cost[i][j]=w(i,j);','''for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
 double t=w(i,j);
 info[i][j]={float(t),0,i==n||j==n?0.:.5*(out[i]+in[j])-t};
}''')
 rep('static int nw14[Max][Max];','')
 area('void chase(', 'void search(',lambda x:re.sub(r'\b(ban|nw14|cost)(\[\w+\]\[\w+\])',lambda m:'info'+m[2]+('.c' if m[1]=='cost' else '.mark'),x))
 rep("cost[z][r.seq[b]]+cost[r.seq[c-1]][x]-cost[y][r.seq[b]]-cost[r.seq[c-1]][u]", "info[z][r.seq[b]].c+info[r.seq[c-1]][x].c-info[y][r.seq[b]].c-info[r.seq[c-1]][u].c")
 rep('nw14[p.at(k-1)][p.at(k)]=stamp;','info[p.at(k-1)][p.at(k)].mark=stamp;')
 rep('ban[r.at(k-1)][r.at(k)]=stamp;','info[r.at(k-1)][r.at(k)].mark=stamp;')
 rep('ban[z][r.seq[b]]==stamp||ban[r.seq[c-1]][x]==stamp','info[z][r.seq[b]].mark==stamp||info[r.seq[c-1]][x].mark==stamp')
 rep('Tour root(ans);','Tour root(ans),r;')
 rep('Tour r=root;','r=root;')
 splice('vector<Item> layer,queue;', 'double keepOpen=', '''static Item pool[2][7];
Item *layer=pool[0],*queue=pool[1];int active=1;
layer[0].pending=cut;layer[0].nw12=paid;
''')
 rep('for(int j=0;j<int(layer.size());j++){\nauto& node=layer[j];auto& p=node.r;', '''double champion=bestSol.util();
for(int j=0;j<active;j++){
auto& node=layer[j];auto& p=z?node.r:root;''')
 rep('if(tsol.beats(bestSol))val=1e10;','if(tsol.util()>champion+1e-13)val=1e10;')
 rep('if(exact.beats(bestSol))val=1e10;','if(exact.util()>champion+1e-13)val=1e10;')
 rep('queue.clear();\nfor(int j=0;j<num;j++){\nauto& p=top[j];\nqueue.push_back({layer[p.who].r,p.next,p.tax});\nauto& row=queue.back().r;', '''active=num;
for(int j=0;j<num;j++){
auto& p=top[j];
auto& item=queue[j];item.pending=p.next;item.nw12=p.tax;
auto& row=item.r;row=z?layer[p.who].r:root;''')
 rep('layer.swap(queue);','swap(layer,queue);')
 rep('auto push=[&](int a,int b,int d){','auto push=[&](int a,int b,int d) __attribute__((always_inline)) {')
 # Probe the key locally instead of dereferencing a second vector for every collision.
 rep('vector<int> stamp(size,-1),who(size);','''struct Slot{uint64_t key;int stamp,index;};
vector<Slot> slots(size,{0,-1,0});''')
 splice('while(stamp[h]==k&&buf[who[h]].key!=key)', 'if(e.val>b.top.val)', '''while(slots[h].stamp==k&&slots[h].key!=key)h=(h+1)&(size-1);
if(slots[h].stamp!=k){
slots[h]={key,k,int(buf.size())};
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[slots[h].index];
''')
 rep('for(int j=0;j<m;j++)if(j!=i){\nint v=a[j];c+=extra[u][v];if(efit)hold+=P[u][v];','for(int j=0;j<m;j++){\nint v=a[j];c+=extra[u][v];if(efit)hold+=P[u][v];')
 # Check only deadlines where new jobs become due.
 rep('for(int d=1;d<=radius;++d) deadline[d]|=deadline[d-1];','''int dueAt[64],events=0;
for(int d=0;d<radius;d++){
 if(deadline[d])dueAt[events++]=d;
 if(d)deadline[d]|=deadline[d-1];
}''')
 rep('for(int d=0;d<radius&&allowed;++d){\nBits pending=remaining&deadline[d];','for(int ev=0;ev<events&&allowed;++ev){\nint d=dueAt[ev];Bits pending=remaining&deadline[d];')
 rep('fill(selected.begin(),selected.end(),-1);','fill_n(selected.begin(),generated,-1);')
 rep('if(next.empty())return{};\nif(int(next.size())>width){','if(next.empty())return{};\nint generated=next.size();\nif(int(next.size())>width){')
 rep('selected.resize(width*(radius+2)+1);','selected.resize(width*(radius+2)+1);')
 rep('while (stamp[h]==k&&next[slot[h]].mask!=child)', 'while (stamp[h]==k&&keys[h]!=child)')
 rep('for(int i=width;i<int(next.size());++i) if(next[i].mask==reference){','''int hash=int((reference*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while(stamp[hash]==k&&keys[hash]!=reference)hash=(hash+1)&(size-1);
if(stamp[hash]==k)for(int i=width;i<int(next.size());++i) if(next[i].mask==reference){''')
if name!='l10':
 changes()
 if name!='f1':exec(P(name+'.py').read_text())
 install()
