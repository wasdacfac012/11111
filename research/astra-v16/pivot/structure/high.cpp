// Offline higher-score successor-distance certificates.
#include "../../global/reader.hpp"
#include "../../global/integer_bound.hpp"
using namespace routing;
using namespace certificate;
constexpr L D=500000;
struct Study{
 unique_ptr<Run> base=make_unique<Run>();
 unique_ptr<A> edge=make_unique<A>();
 vector<Seq> lines;
 int H;
 Sol sol;
 Seq p;
 L w[Max][Max],cheap[Max][Max],loss[Max][Max],seg[Max][Max];
 Z den,target,tplain;
 L decrease,upper;
 void read(const char*path){
   ifstream f(path);Seq q(n);set<Seq> seen;
   while(f>>q[0]){
      for(int i=1;i<n;i++)if(!(f>>q[i]))throw runtime_error("incomplete parent");
      for(int&x:q)--x;
      if(eval(q).bill>capB)throw runtime_error("infeasible parent");
      if(!seen.insert(q).second)continue;
      if(lines.empty())p=q;
      Seq s(n+1);int x=n;
      for(int y:q)s[x]=y,x=y;
      s[x]=n;lines.push_back(s);
   }
   if(p.empty())throw runtime_error("missing parent");
   sol=eval(p);H=Q+sol.arcs.gain;
   assert(H>0);
 }
 void build(){
   base->estimate();
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
      L c=base->charge[i][j];auto e=arc[i][j];
      loss[i][j]=L(H)*e.risk-D*e.gain;
      cheap[i][j]=c==BIG?BIG:L(H)*e.risk*S/D-L(e.gain)*S;
      w[i][j]=c==BIG?BIG:cheap[i][j]+L(min<Z>(Z(1000000000000000LL),Z(H)*c*S/(4*capB)));
   }
   L x=Z(sol.bill)*1000000/capB+2*sol.arcs.risk,term=1000000,sum=term;
   for(int i=1;i<=10;i++){term=term*x/(1000000*i);sum+=term;}
   L denScore=L(Q+100000*(n-1))*sum;
   upper=(10000000000LL*H+denScore-1)/denScore;
   decrease=L(S)*H*60/(2*upper+30);
   den=Z(2)*capB*D;
   tplain=-den*(L(S)*sol.arcs.gain+decrease)+Z(2)*capB*S*H*sol.arcs.risk+Z(2)*D*S*H*(sol.bill-base->M);
   target=tplain-Z(D)*S*H*base->slot.answer;
 }
 int swaps(){
   Seq r(n+2,n);copy(p.begin(),p.end(),r.begin()+1);
   Load a[Max]{};for(int i=0;i<n;i++)a[i+1]=a[i]+job[p[i]];
   for(int i=0;i<n-1;i++)for(int j=i+1;j<n;j++){
      auto l=a[j]-a[i];L fixed=loss[r[i]][r[i+1]]+loss[r[j]][r[j+1]]-loss[r[i]][r[j+1]];
      for(int k=j+1;k<=n;k++){
         L d=fixed+loss[r[k]][r[k+1]]-loss[r[k]][r[i+1]]-loss[r[j]][r[k+1]];
         L c=flip(l,a[k]-a[j]);
         if(Z(capB)*d-Z(D)*H*c>=Z(capB)*D*decrease/S)return 3;
      }
   }
   // Four changed successors force the two interleaving transpositions
   // (i,k) and (j,l). Complete the search with an optimistic pairwise bound.
   vector<vector<L>> E(n+1,vector<L>(n+1));
   L all=LLONG_MIN,row[Max];
   for(int i=0;i<n;i++){
      row[i]=LLONG_MIN;
      for(int k=i+1;k<=n;k++){
         E[i][k]=loss[r[i]][r[i+1]]+loss[r[k]][r[k+1]]-loss[r[i]][r[k+1]]-loss[r[k]][r[i+1]];
         all=max(all,E[i][k]);row[i]=max(row[i],E[i][k]);
      }
   }
   auto possible=[&](L e,L c){return Z(capB)*e-Z(D)*H*c>=Z(capB)*D*decrease/S;};
   for(int i=0;i<n-2;i++)for(int k=i+2;k<n;k++){
      L u[Max],hi=LLONG_MIN,lo=LLONG_MAX;
      for(int j=i+1;j<=n;j++){
         u[j]=flip(a[k]-a[i],a[j]);
         if(j<k)hi=max(hi,u[j]);else if(j>k)lo=min(lo,u[j]);
      }
      if(!possible(E[i][k]+all,lo-hi))continue;
      for(int j=i+1;j<k;j++){
         if(!possible(E[i][k]+row[j],lo-u[j]))continue;
         for(int l=k+1;l<=n;l++)if(possible(E[i][k]+E[j][l],u[l]-u[j]))return 4;
      }
   }
   return 5;
 }
 L debt[Max+1]{};
 void bill(){
   L mandatory=0;
   for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
      int x=p[i],y=p[j];L d=max(0LL,-flip(job[x],job[y]));
      if(preds[y][x]||Hi[x]<Lo[y])mandatory+=d,d=0;
      seg[i][j+1]=d;
   }
   for(int i=n-1;i>=0;i--){
      L z=0;
      for(int j=i+2;j<=n;j++)z+=seg[i][j],seg[i][j]=z+seg[i+1][j];
   }
   L best[Max],next[Max];best[0]=0;fill(best+1,best+n+1,INF);next[0]=0;
   for(int g=1;g<=min(n,64);g++){
      for(int j=1;j<=n;j++){
         next[j]=INF;
         for(int i=0;i<j;i++)next[j]=min(next[j],best[i]+seg[i][j]);
      }
      copy_n(next,n+1,best);debt[g-1]=mandatory+best[n];
   }
   assert(base->M+debt[0]==sol.bill);
 }
 void measure(bool pool){
   vector<bitset<Max>> U(n+1);int distinct=0;
   for(int l=0;l<(pool?lines.size():1);l++)
      for(int i=0;i<=n;i++)if(!U[i][lines[l][i]])U[i][lines[l][i]]=true,distinct++;
   int joint=0,part=0,structural=pool?0:swaps();
   for(int mode=0;mode<(pool?1:2);mode++){
      for(int b=27;b<=34;b++){
         L a=1LL<<b;
         for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
            L c=mode?cheap[i][j]:w[i][j];
            edge->w[i][j]=c==BIG?BIG:c+(!U[i][j]?a:0);
         }
         edge->solve(n+1);
         if(!mode){
            Z gap=den*edge->answer-target;
            if(gap>0)joint=max(joint,int((gap+a*den-1)/(a*den)));
         }else{
            for(int k=0;k<min(n,64);k++)
               if(den*(edge->answer-a*k)>tplain-Z(2)*D*S*H*debt[k])part=max(part,k+1);
         }
      }
   }
   long double score=100.L*H/(Q+100000*(n-1))*exp(-1.L*sol.bill/capB-1.L*sol.arcs.risk/D);
   cout<<(pool?"pool":"anchor")<<","<<n<<","<<(pool?lines.size():1)<<","<<distinct<<","<<fixed<<setprecision(11)<<score<<","<<score+.3L<<","<<upper<<","<<joint<<","<<part<<","<<structural<<","<<max({part,joint,structural})<<"\n";
 }
};
int main(int argc,char**argv){
 AstraTextReader in;if(argc!=2||!in.load()||!in.finish()||n<2)return 2;
 auto a=make_unique<Study>();a->read(argv[1]);a->build();a->bill();a->measure(false);a->measure(true);
}
