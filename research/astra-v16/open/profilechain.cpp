#include "io.hpp"
using namespace routing;
vector<Seq> decompose(){
 int link[Max],next[Max],seen[Max]{};
 fill_n(link,n,-1);fill_n(next,n,-1);
 auto send=[&](auto&&self,int x,int stamp)->bool {
   if(seen[x]==stamp)return false;
   seen[x]=stamp;
   for(int u:post[x])if(link[u]==-1){link[u]=x;return true;}
   for(int u:post[x])if(self(self,link[u],stamp)){link[u]=x;return true;}
   return false;
 };
 for(int a=0;a<n;a++)send(send,topo[a],a+1);
 for(int x=0;x<n;x++)if(link[x]>=0)next[link[x]]=x;
 vector<Seq> c;
 for(int i:topo)if(link[i]<0){
   Seq s;for(int x=i;x>=0;x=next[x])s.push_back(x);
   c.push_back(s);
 }
 return c;
}
long long estimate(const vector<Seq>&c,const Seq&ref,unsigned partition){
 int who[Max],index[Max];Seq spine,selected;
 for(int j=0;j<int(c.size());j++){
   if(partition>>j&1)selected.push_back(j);
   for(int i=0;i<int(c[j].size());i++){
      who[c[j][i]]=j;index[c[j][i]]=i;
   }
 }
 bitset<Max> outside;
 for(int x:ref)if(!(partition>>who[x]&1))spine.push_back(x),outside[x]=1;
 int low[Max]{},high[Max]{};
 long long total=0;
 for(int j:selected){
   int q=0;
   for(int x:c[j]){
      if((preds[x]&outside).any())break;
      ++q;
   }
   high[j]=q;
 }
 for(int i=0;i<=int(spine.size());i++){
    long long size=1;
    for(int j:selected)size*=1+high[j]-low[j];
    total+=size;
    if(i==int(spine.size()))break;
    int x=spine[i];outside.reset(x);
    for(int y:pre[x])low[who[y]]=max(low[who[y]],index[y]+1);
    for(int j:selected)while(high[j]<int(c[j].size())&&(preds[c[j][high[j]]]&outside).none())++high[j];
 }
 return total;
}
#ifndef NO_MAIN
int main(int argc,char**argv){
 AstraTextReader t;if(!t.load())return 1;
 auto c=decompose();Seq p(n);ifstream f(argv[1]);for(int&x:p)f>>x,--x;
 cerr<<argv[1]<<" chains "<<c.size()<<"\n";
 for(int bits=3;bits<=5;bits++){
   vector<long long> vals;
   for(unsigned r=1;r<1u<<c.size();r++)if(__builtin_popcount(r)==bits)vals.push_back(estimate(c,p,r));
   sort(vals.begin(),vals.end());
   cout<<bits<<' '<<vals.size()<<' '<<vals[0]<<' '<<vals[vals.size()/10]<<' '<<vals[vals.size()/2]<<' '<<vals.back()<<'\n';
 }
}
#endif
