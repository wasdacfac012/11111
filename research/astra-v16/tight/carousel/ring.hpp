// Enumerate short alternating cycles through incumbent seams. A closed
// assignment exchange still needs path connectivity and exact resource checks.
namespace ring {
using namespace routing;
constexpr int depthLimit=12;
struct Item {double key;int k;};
struct Gap{int earliest,latest;};
struct Delta{
    Link e;I64 bill;
    double linear(double H,double mu)const{return e.gain-H*(2.e-6*e.risk+invB*mu*bill);}
};
double value(const Sol&s){if(s.bill>capB)return -1;return 100.*(Q+s.arcs.gain)/max(1,Q+100000*(n-1))*exp(-s.arcs.risk*2.e-6-s.bill*invB);}
struct Ring {
   Seq p,out; Sol s;double best,eta,H;
   Load cum[Max];int a[Max],b[Max],id[Max];Gap gap[Max][Max];
   int prec[Max][Max];
   short to[Max],order[depthLimit+2],cuts[depthLimit+2];
   int seq[depthLimit+2];
   vector<Item> cand[Max];double score[Max][Max];
   Link diff[Max][Max];int depth,limit,style;
   long long paths=0,closed=0,legal=0;double ts;
   bool changed=false;
   int use=0;
   void init(const Seq&q,double mu,int mode){
      p=q;s=eval(p);best=value(s);eta=mu;H=Q+s.arcs.gain;style=mode;
      changed=false;use=0;
      for(int i=0;i<=n;i++){
         a[i]=i?p[i-1]:n;b[i]=i<n?p[i]:n;
         if(i<n){id[p[i]]=i;cum[i+1]=cum[i]+job[p[i]];}
         to[i]=-1;
      }
      for(int i=0;i<n;i++){
         int l=-n,h=n;
         for(int j=i;j<n;j++){
            l=max(l,Lo[p[j]]-j);h=min(h,Hi[p[j]]-j);
            gap[i][j+1]={l,h};
         }
      }
      if(edges){
         for(int i=0;i<n;i++){
            fill_n(prec[i+1],n+1,0);
            for(int v:post[p[i]])prec[i+1][id[v]+1]=1;
            int sum=0;
            for(int j=1;j<=n;j++)prec[i+1][j]=prec[i][j]+(sum+=prec[i+1][j]);
         }
      }
      for(int i=0;i<=n;i++){
         auto&C=cand[i];C.clear();
         for(int j=0;j<=n;j++){
            score[i][j]=-1.e80;
            if(i==j)continue;
            int x=a[i],y=b[j];if(x==y)continue;
            if(x==n){if(Lo[y])continue;}
            else if(y==n){if(Hi[x]<n-1)continue;}
            else if(Lo[x]+1>Hi[y]||Hi[x]+1<Lo[y]||preds[x][y]||(succs[x]&preds[y]).any())continue;
            auto&d=diff[i][j]=arc[x][y]-arc[x][b[i]];
            auto cost=[](Link v,double h){return v.gain-h*2.e-6*v.risk;};
            Load r=cum[j]-cum[i];
            I64 A=flip(job[x],r),B=flip(r,job[y]); 
            double charge=mode==0?min(A,B):mode==1?.5*(A+B):0.;
            double penalty=0;
            if(mode>=3){
               // Largest tandem extent whose two shifted packet windows meet.
               int l=0,h=1+min(i,n-j);
               while(l+1<h){
                  int m=(l+h)/2;
                  auto L=gap[i-m][i],R=gap[j][j+m];
                  if(max(i+L.earliest,j+R.earliest)<=min(i+L.latest,j+R.latest)&&
                    !(edges&&j+m<=i-m&&prec[j+m][i]-prec[j][i]!=prec[j+m][i-m]-prec[j][i-m]))l=m;
                  else h=m;
               }
               double span=max(1,l),dist=abs(i-j);
               double disruption=log1p((dist-1.)/span);
               penalty=(mode==3?5600.:mode==4?11200.:22400.)*disruption;
               charge=.5*(A+B);
            }
            double z=cost(d,H)-H*invB*mu*charge;
            double center=cost(arc[a[i]][b[i]]-arc[a[j]][b[j]],H)*.5;
            score[i][j]=z+center;z-=penalty;
            C.push_back({z+center,j});
         }
         int k=min((int)C.size(),limit);
         partial_sort(C.begin(),C.begin()+k,C.end(),[](Item u,Item v){return u.key>v.key;});C.resize(k);
      }
   }
   void check(int k, Link e){
      ++closed;
      int j=cuts[0],t=j;
      I64 fee=s.bill;Load prefix=cum[t];
      for(int m=0;m<k-1;m++){
          int l=to[j];
          if(l==cuts[k-1])return;
          int h=0;while(cuts[h]!=l)++h;
          int r=cuts[h+1];
          auto z=gap[l][r];if(t-l<z.earliest||t-l>z.latest)return;
          if(edges){
             for(int d=0;d<m;d++){
                int x=seq[d];if(cuts[x]<l)continue;
                int u=cuts[x],v=cuts[x+1];
                if(prec[r][v]-prec[l][v]!=prec[r][u]-prec[l][u])return;
             }
          }
          Load w=cum[r]-cum[l];
          fee+=(prefix.tok-cum[l].tok)*w.fee;
          prefix=prefix+w;t+=r-l;seq[m]=h;j=r;
      }
      if(to[j]!=cuts[k-1]||fee>capB)return;
      ++legal;
      Sol total{fee,s.arcs+e};
      double v=value(total);
      if(v>best+1.e-11){
         out=p;t=cuts[0];for(int m=0;m<k-1;m++){
            int u=seq[m];copy(p.begin()+cuts[u],p.begin()+cuts[u+1],out.begin()+t);t+=cuts[u+1]-cuts[u];
         }
         auto checked=eval(out);
         assert(checked.bill==total.bill&&checked.arcs.gain==total.arcs.gain&&checked.arcs.risk==total.arcs.risk);
         best=v;changed=true;use=k;
      }
   }
   bool expand(int root,int x,int k,double gain,Link e){
      ++paths;
      if((paths&32767)==0&&sec()>ts)return false;
      if(k>=5&&(k&1)&&gain+score[x][root]>=-3000.){
         to[x]=root;check(k,e+diff[x][root]);to[x]=-1;
      }
      if(k==depth)return true;
      for(auto item:cand[x]){
         if(gain+score[x][item.k]<0)continue;
         int y=item.k;if(to[y]!=-1)continue;
         int r=k;for(;r&&cuts[r-1]>y;r--)cuts[r]=cuts[r-1];
         cuts[r]=y;to[x]=y;
         if(!expand(root,y,k+1,gain+score[x][item.k],e+diff[x][y]))return false;
         to[x]=-1;for(;r<k;++r)cuts[r]=cuts[r+1];
      }
      return true;
   }
   bool run(const Seq&q,int length,int width,int mode,double end,double mu=1.){
      limit=width;depth=length;ts=end;init(q,mu,mode);
      for(int i=0;i<=n;i++){
         cuts[0]=i;
         if(!expand(i,i,1,0,{}))return false;
      }
      return true;
   }
};
}
