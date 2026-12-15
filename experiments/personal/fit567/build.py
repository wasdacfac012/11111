from pathlib import Path
here=Path(__file__).resolve().parent
common="""auto attrs=[&](const Tour& p,int k,int a,int b,int d,int u,int v,double q,I64 delta){
int x=p.at(a-1),y=p.at(a),m=p.at(b-1),z=p.at(b),h=p.at(d-1),t=p.at(d);
double weak=n*loss(u,v),l1=loss(x,z)*n,l2=loss(m,t)*n,l3=loss(h,y)*n;
double w1=k==d?l2:l1,w2=k==b?l2:l3;
double angle=abs(out[u]-in[v])*n;
double ratio=(d-a)/double(n);
double inv=(u==n||v==n)?0.:n*w(v,u);
double tax=delta*invB*n;
double d1=(b-a)/double(n),d2=(d-b)/double(n);
return array<double,20>{
n*(q-prev)+weak,weak,weak*weak,n*(out[u]+in[v]),angle,
w1+w2,abs(w1-w2),inv,tax,abs(tax),
ratio,ratio*ratio,min(d1,d2),double(min(b-a,d-b)==1),double(k==b),
double(k==a),double(k==d?d-b:b-a)/n,double(u==n||v==n),u==n?0.:(Hi[u]-Lo[u])/double(n),v==n?0.:(Hi[v]-Lo[v])/double(n)
};
};
"""
# If k=a, outstanding is l2, if k=b outstanding l3, if k=d outstanding l1.
def collect():
 s=(here/'base.cc').read_text().replace('return chrono::duration<double>(Clock::now()-start).count();','return 0.;')
 s=s[:s.index('int main(){')]+"""int main(int argc,char**argv){
using namespace routing;
if(!readProblem()||n<60)return 0;
int span=0;for(int i=0;i<n;i++)span+=Hi[i]-Lo[i];if(span<76*n)return 0;
for(int k=1;k<=2;k++){
ifstream f(argv[k]);Seq order(n);for(int& t:order){f>>t;--t;}assert(f);
bestSol=cheap=Sol{};keep(order);assert(bestSol.bill<=capB);
rate=1;rankEdges();chase(4.2,.093);
}
}
"""
 s=s.replace('while(sec()<stop){\ndouble rent=0;',common+'while(tries<960){\ndouble rent=0;')
 s=s.replace('if(!freeRun&&tries%87==0)combine(ans,r.seq,rnd(2),stop);','')
 s=s.replace('double keepOpen=.81+.14*roll();','''double keepOpen=.70+.32*roll();
struct Record{array<double,20>x;int parent;};
Record hist[18][10];int counts[18],at=-1,jj=-1;double bestReturn=-1e30;
''')
 s=s.replace('int breadth=4+rnd(4);','int breadth=7+rnd(3);')
 s=s.replace('row.apply(p.m,p.v);','''row.apply(p.m,p.v);
const auto &p0=layer[p.who].r;
auto [a,b,c,d]=p.m;
counts[z]=num;
double score0=p.v.util()-p.tax;
hist[z][j]={attrs(p0,layer[p.who].pending,a,b,d,p.u,p.vv,score0,p.v.bill-p0.value.bill),p.who};
double future=p.v.util()-p.tax*.45;
if(future>bestReturn){bestReturn=future;at=z;jj=j;}''')
 s=s.replace('layer.swap(queue);\n}\n}else\nfor(int t=0;t<depth','''layer.swap(queue);
}
if(at>=1){
int win=hist[at][jj].parent;
for(int d=at-1;d>=0;d--){
int count=counts[d];
if(count>=2){
int neg=(win+1+(tries*31+d*83)%(count-1))%count;
float v[21];v[0]=flat?0:freeRun?1:2;
for(int i=0;i<20;i++)v[1+i]=hist[d][win].x[i]-hist[d][neg].x[i];
fwrite(v,sizeof(v),1,stdout);
}
win=hist[d][win].parent;
}
}
}else
for(int t=0;t<depth''')
 assert 'fwrite(v,' in s and 'tries<960' in s and 'score0=' in s
 return s
if __name__=='__main__':Path('collect.cpp').write_text(collect())
