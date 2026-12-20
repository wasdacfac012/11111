// Same constructive engine with simultaneous dual reoptimization at checkpoints.
#include "livecut.hpp"
#define main original_static_main
#include "certconstruct.cpp"
#undef main
struct LiveModel:Model{
 certmatch::Reprice lift;
 int period=24;
 void construct(){
    vector<Label> rows(1),next;rows[0].begin(d);next.reserve(width);
    vector<Choice> store;store.reserve(width*kth);
    for(int t=0;t<n;t++){
       if(sec()>3.91)break;
       if(period&&t&&!(t%period)){
          vector<Table::State*> a,p;
          for(auto &r:rows)a.push_back(&r.edge),p.push_back(&r.slot);
          lift.apply(d.edge,a);lift.apply(d.slot,p);
       }
       store.clear();next.clear();
       for(int i=0;i<int(rows.size());i++)screen(rows[i],t,i,store);
       sort(store.begin(),store.end());
       for(auto q:store){
          auto &p=rows[q.index];auto visited=p.rent.seen;visited.set(q.j);
          bool repeat=false;
          for(auto &a:next)if(a.last==q.j&&a.rent.seen==visited){repeat=true;break;}
          if(repeat)continue;
          next.push_back(p);auto&b=next.back();
          b.extend(d,t,q.j,q.delta);b.path.push_back(q.j);
          if(t==n-1)record(b.path);
          if(int(next.size())>=width)break;
       }
       rows.swap(next);if(rows.empty())return;
    }
 }
};
#ifndef LIVECUT_NO_MAIN
int main(int argc,char **argv){
 AstraTextReader f;if(!f.load()||!f.finish())return 2;
 auto m=make_unique<LiveModel>();
 if(argc>1)m->period=atoi(argv[1])?max(1,(n+23)/24):0;
 m->record(topo);
 if(m->d.make(max(1LL,Q+60000LL*(n-1)),14))m->construct();
 auto &r=m->lift;
 cerr<<"rounds="<<r.rounds<<" collected="<<r.collected<<" updates="<<r.updated<<" touched="<<r.touched<<" valid="<<m->valid<<" sec="<<sec()<<"\n";
 if(m->ans.empty())return 3;
 for(int i:m->ans)cout<<i+1<<' ';cout<<'\n';
}
#endif
