#pragma once
namespace certificate{
using namespace routing;
using L=long long;
using Z=__int128_t;
constexpr L BIG=L(1)<<59,S=100000;
inline string digits(Z z){
    if(z<0)return "-"+digits(-z);
    string v;do{v.push_back('0'+z%10);z/=10;}while(z);reverse(v.begin(),v.end());return v;
}
struct A{
    L w[Max][Max],u[Max],v[Max],answer;
    void solve(int m){
       L d[Max];int mate[Max+1],via[Max];
       fill_n(mate,m+1,-1);fill_n(u,m,0);fill_n(v,m,0);
       for(int x=0;x<m;x++){
          int t=m;mate[t]=x;bitset<Max> done;fill_n(d,m,BIG);
          do{
             int i=mate[t],j=-1;L step=BIG;
             for(int y=0;y<m;y++)if(!done[y]){
                if(w[i][y]<BIG){
                   L c=w[i][y]-u[i]-v[y];
                   if(c<d[y])d[y]=c,via[y]=t;
                }
                if(d[y]<step||(d[y]==step&&mate[y]==-1))step=d[y],j=y;
             }
             assert(j>=0&&step<BIG/2);
             u[x]+=step;
             for(int y=0;y<m;y++)if(done[y])u[mate[y]]+=step,v[y]-=step;else if(d[y]<BIG)d[y]-=step;
             done[j]=true;t=j;
          }while(mate[t]!=-1);
          while(t<m){mate[t]=mate[via[t]];t=via[t];}
       }
       answer=0;
       for(int i=0;i<m;i++){
           assert(mate[i]>=0&&u[mate[i]]+v[i]==w[mate[i]][i]);
           for(int j=0;j<m;j++)assert(u[i]+v[j]<=w[i][j]);
           answer+=w[mate[i]][i];
       }
    }
};
struct Run{
  struct Line{L x,y,W,o,p;};
  Line basis[Max];
  L M,total,ref[Max],base[Max],charge[Max][Max],plain[Max][Max];
  int k=0,links=0;
  A slot,edge;
  void build(){
      Seq p(n);iota(p.begin(),p.end(),0);
      sort(p.begin(),p.end(),[](int a,int b){return job[a].tok*job[b].fee<job[b].tok*job[a].fee;});
      M=fixedBill;k=0;total=0;L y=0,w=0;
      for(int i:p){
         auto [o,f]=job[i];M+=total*f;ref[i]=total;
         if(o)basis[k++]={total,y,w,o,f};
         base[i]=o*(2*y+f)-2*total*f;
         w+=o*(2*y+f);total+=o;y+=f;
      }
      basis[k]={total,y,w,1,0};
  }
  Line line(L t)const{
      int l=0,r=k;
      while(l<r){int j=(l+r+1)/2;if(basis[j].x<=t)l=j;else r=j-1;}
      return basis[l];
  }
  // Rounded integral of twice the curve, entirely in integers.
  L W(L t,bool up)const{
      auto a=line(t);L z=t-a.x;
      return a.W+2*z*a.y+(z*z*a.p+(up?a.o-1:0))/a.o;
  }
  L unit(int i,L t)const{
      return max(0LL,2*job[i].fee*t+base[i]+W(t,false)-W(t+job[i].tok,true));
  }
  L adjacent(int i,int j)const{
      if(i==n)return unit(j,0);
      if(j==n)return unit(i,total-job[i].tok);
      auto [o,p]=job[i]+job[j];L lo=0,hi=total-o;
      while(lo<hi){
          L t=(lo+hi)/2;auto a=line(t),b=line(t+o);
          Z left=Z(b.y*a.o)*b.o+Z(t+o-b.x)*b.p*a.o;
          Z right=Z(p+a.y)*a.o*b.o+Z(t-a.x)*a.p*b.o;
          if(left>right)lo=t+1;else hi=t;
      }
      auto F=[&](L t){return unit(i,t)+unit(j,t+job[i].tok);};
      return lo?min(F(lo),F(lo-1)):F(lo);
  }
  void estimate(){
      build();
      Seq order(n);iota(order.begin(),order.end(),0);
      sort(order.begin(),order.end(),[](int a,int b){return job[a].tok<job[b].tok;});
      for(int x=0;x<n;x++)for(int t=0;t<n;t++){
          auto&w=slot.w[x][t];w=BIG;if(t<Lo[x]||t>Hi[x])continue;
          L force=0,prefix[Max]={};int used=0,h=0;
          for(int y:order)if(x!=y){
             if(preds[x][y]||Hi[y]<t){force+=job[y].tok;++used;}
             else if(!succs[x][y]&&Lo[y]<=t){
                prefix[h+1]=prefix[h]+job[y].tok;++h;
             }
          }
          int r=t-used;if(r<0||r>h)continue;
          L lo=force+prefix[r],hi=force+prefix[h]-prefix[h-r];
          w=unit(x,clamp(ref[x],lo,hi));
      }
      slot.solve(n);links=0;
      for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
          plain[i][j]=charge[i][j]=BIG;if(i==j)continue;
          if(i==n||j==n){
             int x=i==n?j:i,t=i==n?0:n-1;
             if(slot.w[x][t]>=BIG)continue;
             plain[i][j]=adjacent(i,j);
             charge[i][j]=max(0LL,plain[i][j]-slot.u[x]-slot.v[t]);links++;
             continue;
          }
          if(preds[i][j]||(succs[i]&preds[j]).any())continue;
          L best=BIG,high=-BIG;
          for(int t=max(Lo[i],Lo[j]-1);t<=min(Hi[i],Hi[j]-1);t++){
             L x=slot.w[i][t],y=slot.w[j][t+1];if(x==BIG||y==BIG)continue;
             L dual=slot.u[i]+slot.u[j]+slot.v[t]+slot.v[t+1];
             best=min(best,x+y-dual);high=max(high,dual);
          }
          if(best==BIG)continue;
          plain[i][j]=adjacent(i,j);charge[i][j]=max(best,plain[i][j]-high);links++;
      }
  }
  pair<Z,Z> bound(int H,int mu,bool joint){
      for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
         L c=joint?charge[i][j]:plain[i][j];auto e=arc[i][j];
         edge.w[i][j]=c==BIG?BIG:static_cast<L>(min<Z>(Z(1000000000000000LL),Z(H)*mu*c*S/(4*capB)))+L(H)*e.risk*S/500000-L(e.gain)*S;
      }
      edge.solve(n+1);
      Z D=Z(2)*capB*S*H;
      Z N=Z(2)*capB*(-Z(edge.answer)-Z(S)*(H-Q))+
          Z(S)*H*(2*Z(mu-1)*capB-Z(mu)*(2*M+(joint?slot.answer:0)));
      return {N,D};
  }
};
}
