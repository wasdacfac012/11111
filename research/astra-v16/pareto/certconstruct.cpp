// Cold construction using protected lower bounds. No reference route input.
#include "certprefix.hpp"
using namespace certprefix;
struct Label:Prefix{Seq path;};
struct Choice{
 L key;int index,j;I delta;
 bool operator<(const Choice&b)const{return tie(key,index,j)<tie(b.key,b.index,b.j);}
};
struct Model{
 Certificate d;
 int width=40,kth=10;
 bool detailed=true;
 L scans=0,consults=0,valid=0;
 Seq ans;double best=-1;
 void record(const Seq&v){
    auto z=eval(v);if(z.bill>capB)return;
    ++valid;double merit=(Q+z.arcs.gain)*exp(-z.arcs.risk/500000.-z.bill*invB);
    if(merit>best)ans=v,best=merit;
 }
 void screen(Label &a,int t,int u,vector<Choice>&store){
    vector<Choice> options;options.reserve(32);
    int due[Max]{},last=n-1;
    for(int i:a.rent.rem)++due[Hi[i]];
    for(int h=t,num=t;h<n;h++)if((num+=due[h])>h){last=h;break;}
    I left=capB*unit-a.rent.bound;
    for(int j:a.rent.rem){
       if(Hi[j]>last||Lo[j]>t||(preds[j]&~a.rent.seen).any())continue;
       if(d.edge.cost[a.last][j]>=certmatch::inf||d.slot.cost[t][j]>=certmatch::inf)continue;
       I lower=max(d.f.slot[t][j],d.f.edge[a.last][j]);
       if(lower>left)continue;
       ++scans;L z=a.after(d,t,j,lower);
       if(!detailed)z-=a.edge.extra+a.slot.extra+d.edge.adjustment(a.edge,a.last,j)+d.slot.adjustment(a.slot,t,j);
       options.push_back({z,u,j,lower});
    }
    if(int(options.size())>kth){
       nth_element(options.begin(),options.begin()+kth,options.end());
       options.resize(kth);
    }
    for(auto m:options){
       ++consults;
       I x=a.rent.delta(d.f,m.j);assert(x>=m.delta);if(x>left)continue;
       m.key+=2*(d.bill(a.rent.bound+x)-d.bill(a.rent.bound+m.delta));
       m.delta=x;store.push_back(m);
    }
 }
 void search(){
    vector<Label> rows(1),next;rows[0].begin(d);next.reserve(width);
    vector<Choice> store;store.reserve(width*kth);
    for(int t=0;t<n;t++){
       if(sec()>3.94)break;
       store.clear();next.clear();
       for(int i=0;i<int(rows.size());i++)screen(rows[i],t,i,store);
       sort(store.begin(),store.end());
       for(auto q:store){
          auto &p=rows[q.index];auto visited=p.rent.seen;visited.set(q.j);
          bool repeated=false;
          for(auto &a:next)if(a.last==q.j&&a.rent.seen==visited){repeated=true;break;}
          if(repeated)continue;
          next.push_back(p);auto&b=next.back();
          b.extend(d,t,q.j,q.delta);b.path.push_back(q.j);
          if(t==n-1)record(b.path);
          if(int(next.size())>=width)break;
       }
       rows.swap(next);if(rows.empty())return;
    }
 }
 static L residual(const Table& a,const Table::State&m,Table& r){
    vector<int> left,right;
    for(int v=0;v<a.n*2;v++)if(m.live[a.group[v]]&a.bit[v]){
       if(v<a.n)left.push_back(v);else right.push_back(v-a.n);
    }
    assert(left.size()==right.size());r.n=left.size();
    for(int i=0;i<r.n;i++)for(int j=0;j<r.n;j++)r.cost[i][j]=a.cost[left[i]][right[j]];
    if(!r.solve())throw logic_error("unrealizable completion");
    L opt=0;
    for(int i=0;i<r.n;i++)opt+=2*r.cost[i][r.row[i]];
    assert(opt>=m.bound());
    return opt-m.price;
 }
 void diagnose(){
    Prefix a;a.begin(d);auto inner=make_unique<Table>();
    L gapA=0,gapB=0,takenA=0,takenB=0;int sampled=0;
    for(int t=0;t<n;t++){
       if((t+1)%max(1,n/12)==0||t==n-1){
          if(sec()>3.9)break;
          ++sampled;
          gapA+=residual(d.edge,a.edge,*inner);gapB+=residual(d.slot,a.slot,*inner);
          takenA+=a.edge.extra;takenB+=a.slot.extra;
       }
       I step=a.rent.delta(d.f,ans[t]);a.extend(d,t,ans[t],step);
    }
    cerr<<" sampled="<<sampled<<" edge_gain="<<takenA<<" edge_gap="<<gapA<<" slot_gain="<<takenB<<" slot_gap="<<gapB;
 }
};
int main(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 auto m=make_unique<Model>();
 if(argc>1)m->detailed=atoi(argv[1]);
 if(argc>2)m->width=clamp(atoi(argv[2]),1,200);
 if(argc>3)m->kth=clamp(atoi(argv[3]),1,Max);
 L h=max(1LL,Q+60000LL*(n-1));
 m->record(topo);
 if(m->d.make(h,14)){
    cerr<<setprecision(10)<<"pre="<<sec();
    m->search();
    cerr<<" search_end="<<sec()<<" valid="<<m->valid<<" scans="<<m->scans<<" committed="<<m->consults;
    if(!m->ans.empty()&&argc>4)m->diagnose();
 }
 cerr<<" total="<<sec()<<"\n";
 if(m->ans.empty())return 3;
 for(int i:m->ans)cout<<i+1<<' ';cout<<'\n';return 0;
}
