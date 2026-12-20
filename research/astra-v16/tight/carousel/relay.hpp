// Cyclic reassignment of separated equal-cardinality packets, linearized surrogate.
namespace relay {
using namespace routing;
struct Gain {
    Link e;
    I64 bill;
    Gain operator+(Gain x)const{return {e+x.e,bill+x.bill};}
    double linear(double H,double eta)const{return e.gain-H*(e.risk*2e-6+bill*eta*invB);}
};
double value(const Sol&s){
   if(s.bill>capB)return -1;
   return 100.*(Q+s.arcs.gain)/max(1,Q+100000*(n-1))*exp(-s.arcs.risk*2e-6-s.bill*invB);
}
struct Table{
    Seq p; Sol s;bool rev;
    int d,last;
    Load cum[Max],size[Max];int id[Max],lo[Max],hi[Max];
    double best=0,eta=1;
    Seq out,plan;
    double step[Max][Max],dp[Max];int prev[Max];Gain change[Max][Max],g[Max];
    Link e(int i,int j)const{int a=i<0?n:p[i],b=j>=n?n:p[j];return rev?arc[b][a]:arc[a][b];}
    Link diff(int i,int j)const{return e(i-1,j)+e(j+d-1,i+d)-e(i-1,i)-e(i+d-1,i+d);}
    void init(const Seq&q,bool back,int width,double mu){
       p=q;s=eval(p);rev=back;d=width;last=n-d;best=value(s);eta=mu;
       plan.clear();out.clear();
       if(rev)reverse(p.begin(),p.end());
       for(int i=0;i<n;i++){
          id[p[i]]=i; Load a=job[p[i]];if(rev)swap(a.tok,a.fee);
          cum[i+1]=cum[i]+a;
       }
       double H=Q+s.arcs.gain;
       for(int i=0;i<=last;i++){
          size[i]=cum[i+d]-cum[i];
          lo[i]=0;hi[i]=last;
          for(int t=0;t<d;t++){
             int u=p[i+t];
             lo[i]=max(lo[i],(rev?n-1-Hi[u]:Lo[u])-t);
             hi[i]=min(hi[i],(rev?n-1-Lo[u]:Hi[u])-t);
             for(int v:(rev?post[u]:pre[u]))if(id[v]<i)lo[i]=max(lo[i],id[v]-d+1);
             for(int v:(rev?pre[u]:post[u]))if(id[v]>=i+d)hi[i]=min(hi[i],id[v]-d);
          }
          for(int x=lo[i];x<i-d;x++){
             change[x][i]={diff(x,i),flip(cum[i]-cum[x+d],size[i])};
             step[x][i]=change[x][i].linear(H,mu);
          }
       }
    }
    void solve(){
       for(int a=0;a<=last;a++){
          dp[a]=0;g[a]={};
          for(int j=a+d+1;j<=hi[a];j++){
             int opt=lo[j]<=a?a:-1;double z=opt>=0?step[a][j]:-1.e80;
             for(int k=max(a+d+1,lo[j]);k<j-d;++k){
                double v=dp[k]+step[k][j];
                if(v>z)z=v,opt=k;
             }
             dp[j]=z;if(opt<0||z< -1.e70)continue;
             prev[j]=opt;g[j]=g[opt]+change[opt][j];
             Gain b=g[j]+Gain{diff(j,a),flip(size[a],cum[j+d]-cum[a+d])};
             Sol total{s.bill+b.bill,s.arcs+b.e};
             double v=value(total);
             if(v>best+1.e-11){
                best=v;plan.clear();out=p;
                for(int t=j;t!=a;t=prev[t]){
                   plan.push_back(t);copy_n(p.begin()+t,d,out.begin()+prev[t]);
                }
                plan.push_back(a);
                copy_n(p.begin()+a,d,out.begin()+j);
                if(rev)reverse(out.begin(),out.end());
                auto checked=eval(out);
                assert(checked.bill==total.bill&&checked.arcs.gain==total.arcs.gain&&checked.arcs.risk==total.arcs.risk);
             }
          }
       }
    }
};
}
