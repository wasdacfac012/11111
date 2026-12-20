#pragma once
namespace scriptdp {
using namespace routing;
constexpr int W=13,Limit=1<<W;
struct Engine{
 struct Label{double value;int last,step;};
 struct Back{int task,source;};
 vector<Label> rows[Limit];
 vector<Back> trace;
 int finish[Max],start[Max],position[Max];
 double merit[Max][Max];
 I64 amount[Limit],sumSlot[W];
 int period=0,peak=0;long long states=0,comparisons=0;
 int volume(const Seq&stream,int width=W,int cap=INT_MAX){
    fill_n(start,n,-1);
    for(int i=0;i<int(stream.size());i++){
       int x=stream[i];if(start[x]<0)start[x]=i;finish[x]=i;
    }
    int active=0,work=0;
    for(int i=0;i<int(stream.size());i++){
       int x=stream[i];work+=1<<active;if(work>cap)return INT_MAX;
       if(start[x]==i&&finish[x]!=i&&++active>width)return INT_MAX;
       if(start[x]!=i&&finish[x]==i)--active;
    }
    return work;
 }
 // Longest increasing subsequence over the new full route's ranks.
 Seq merge(const Seq&stream,const Seq&path){
   int order[Max],seq[Max],ind[Max],length=0;
   for(int i=0;i<n;i++)order[path[i]]=i;
   Seq prev(stream.size(),-1);
   for(int i=0;i<int(stream.size());i++){
      int y=order[stream[i]];
      int d=lower_bound(seq,seq+length,y)-seq;
      if(d)prev[i]=ind[d-1];
      seq[d]=y;ind[d]=i;length=max(length,d+1);
   }
   Seq pairs;
   for(int i=ind[length-1];i!=-1;i=prev[i])pairs.push_back(i);
   Seq out;out.reserve(stream.size()+n-length);
   int a=0,b=0;
   for(auto t=pairs.rbegin();t!=pairs.rend();++t){
      while(a<*t)out.push_back(stream[a++]);
      while(b<order[stream[a]])out.push_back(path[b++]);
      out.push_back(stream[a++]);++b;
   }
   out.insert(out.end(),stream.begin()+a,stream.end());
   out.insert(out.end(),path.begin()+b,path.end());
   return out;
 }
 void price(double H){
   for(int x=0;x<n;x++)for(int y=0;y<=n;y++)merit[x][y]=arc[y][x].gain-H*arc[y][x].risk/500000.;
 }
 Seq solve(const Seq&s,double rate,double until){
    int work=volume(s);
    if(work==INT_MAX||work>8000000)return {};
    int live=0,closed=0;I64 sum=0;
    trace.clear();trace.reserve(work+1);trace.push_back({n,0});
    rows[0].assign(1,Label{0,n,0});amount[0]=0;
    for(int i=0;i<(int)s.size();i++){
       if((i&15)==0&&sec()>=until)return {};
       int x=s[i];bool first=start[x]==i,last=finish[x]==i;
       int mark=0;
       if(!first)mark=1<<position[x];
       if(first&&!last){
          int slot=__builtin_ctz((~live)&(Limit-1));mark=1<<slot;position[x]=slot;
          sumSlot[slot]=job[x].tok;
          for(int a=live;;a=(a-1)&live){
            rows[a|mark].clear();amount[a|mark]=amount[a]+job[x].tok;
            if(!a)break;
          }
       }
       int need=0;bool ready=true;
       for(int y:pre[x])if(finish[y]>i){
         if(start[y]>i){ready=false;break;}
         need|=1<<position[y];
       }
       int mask=live&~mark;
       for(int a=mask;;a=(a-1)&mask){
          auto&v=rows[a];++states;
          int t=closed+__builtin_popcount((unsigned)a);
          double best=-1e100;int b=-1;
          if(ready&&(a&need)==need&&t>=Lo[x]&&t<=Hi[x]){
             comparisons+=v.size();
             for(auto&z:v){
               double c=z.value+merit[x][z.last];
               if(c>best)best=c,b=z.step;
             }
          }
          if(last){
             if(first)v.clear();
             else {v.swap(rows[a|mark]);rows[a|mark].clear();}
          }
          if(b>=0){
             best-=rate*((sum+amount[a])*job[x].fee);
             auto&dest=last?v:rows[a|mark];
             auto it=find_if(dest.begin(),dest.end(),[&](auto&z){return z.last==x;});
             if(it==dest.end()||it->value<best){
                Label rec{best,x,(int)trace.size()};
                if(it==dest.end())dest.push_back(rec);else *it=rec;
                trace.push_back({x,b});
             }
             peak=max(peak,int(dest.size()));assert(dest.size()<=2*W+1);
          }
          if(a==0)break;
       }
       if(last){++closed;sum+=job[x].tok;live&=~mark;}else live|=mark;
    }
    ++period;if(rows[0].empty())return {};
    auto chosen=*max_element(rows[0].begin(),rows[0].end(),[](auto&a,auto&b){return a.value<b.value;});
    int b=chosen.step;Seq q;
    while(b){q.push_back(trace[b].task);b=trace[b].source;}
    reverse(q.begin(),q.end());assert(q.size()==size_t(n));
    return q;
 }
};
}
