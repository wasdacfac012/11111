#define INTERLOCK_TEST
#include "interlock.cpp"
#include "activate.hpp"
struct Flex:Run{
 activation::Project gen;
 vector<int> order;
 int rank[Max];
 void collect(const Seq&p){
    gen.collect(p,until);
    order.resize(gen.choices.size());iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[&](int i,int j){return gen.choices[i].merit>gen.choices[j].merit;});
    for(int i=0;i<n;i++)rank[p[i]]=i;
 }
 void prepare(const Seq&p){
    mobile.clear();bands.clear();Bits used;
    int count=min(6,n/8),limit=min<int>(order.size(),3*n);
    auto take=[&](int x,bool side){
       if(used[x]||int(mobile.size())>=count)return;
       int j=rank[x];Bits set;set[x]=1;
       int k=side?j-1:j+1;
       for(int h=0;h<2;h++){
          if(k<0||k>=n||used[p[k]])break;
          int z=p[k];
          double v=side?w[z][x]:w[x][z];
          if(v<40000+g()%60000)break;
          set[z]=1;x=z;k+=side?-1:1;
       }
       used|=set;mobile.push_back(set);
    };
    for(int h=0;h<4*count&&int(mobile.size())<count;h++){
       if(h%4==3||!limit){take(p[g()%n],g()%2);continue;}
       auto&a=gen.choices[order[(h==0?attempts:g())%limit]];
       if(g()%2)take(a.a,true);
       take(a.b,false);take(a.a,true);
    }
    Seq v;for(int x:p)if(!used[x])v.push_back(x);
    Bits done;
    for(int t=0;t<int(v.size());){
       int l=min(int(v.size()-t),3+int(g()%3));
       vector<vector<Bits>> classes(l);
       for(int s=1;s<(1<<l);s++){
          Bits a=done;for(int j=0;j<l;j++)if(s>>j&1)a.set(v[t+j]);
          classes[__builtin_popcount(s)-1].push_back(a);
       }
       done=classes.back().front();
       for(auto&c:classes)bands.push_back(move(c));t+=l;
    }
 }
 Seq run(Seq p,double limit){
    until=limit;double score=points(p);collect(p);
    while(sec()<until-.01){
       init(p,eval(p).bill>capB*.9998?1+g()%100:1.);
       prepare(p);attempts++;
       if(!build(bands,mobile))continue;
       auto q=optimize();if(q.empty())break;
       complete++;double z=points(q);
       if(z>score+1.e-10){score=z;p=q;updates++;collect(p);}
    }
    return p;
 }
};
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);for(int&i:p){if(!(f>>i))return 3;--i;}
 auto s=make_unique<Flex>();double start=s->points(p);if(start<0)return 4;
 auto q=s->run(p,sec()+atof(argv[2]));
 cerr<<setprecision(12)<<argv[1]<<" "<<s->attempts<<" "<<s->complete<<" "<<s->mats<<" "<<s->labels<<" "<<s->updates<<" "<<start<<" "<<s->points(q)-start<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}
