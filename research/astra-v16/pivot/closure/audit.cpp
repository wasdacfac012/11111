// Included after Planner by audit.py, which preserves the original construction prices
// and injects a second table of downward-rounded arc losses.
using Money=vector<vector<L>>;
constexpr L limitK=100000000000000LL;
struct Kernel{
 Money K;
 vector<L> tail;
 L operator()(int x,int k)const{return K[k][x]+tail[k];}
 Kernel(int c,Seq T,const Seq &axis,Money &d,bool debit){
    T.push_back(n);
    // d[y][x] stores the remaining charge on x -> y.
    for(int y:T){
        vector<L> z=d[y];
        bool done[Max]{};
        for(int i=0;i<n;i++)done[i]=axis[i]==c;
        while(true){
           L best=limitK;int u=-1;
           for(int i=0;i<n;i++)if(!done[i]&&z[i]<best)u=i,best=z[i];
           if(u<0)break;
           done[u]=true;
           for(int i=0;i<=n;i++)z[i]=min(z[i],best+d[u][i]);
        }
        K.emplace_back(move(z));
    }
    tail.resize(T.size());
    for(int k=int(T.size())-2;k>=0;k--)tail[k]=tail[k+1]+K[k+1][T[k]];
    if(!debit)return;
    // Saturated nonnegative charges. Only indices with allowed hits can advance.
    for(int t=0;t<(int)T.size();t++){
       int y=T[t];
       for(int x=0;x<=n;x++){assert(d[y][x]>=K[t][x]);d[y][x]-=K[t][x];}
    }
    vector<L> sub(n+1);
    for(int y=0;y<n;y++)if(axis[y]!=c){
       fill(sub.begin(),sub.end(),0);
       for(auto &z:K)for(int x=0;x<=n;x++)sub[x]=max(sub[x],z[x]-z[y]);
       for(int x=0;x<=n;x++){assert(d[y][x]>=sub[x]);d[y][x]-=sub[x];}
    }
 }
};
struct Meter{
 int count=0,hit=0,top3=0;
 double surprise=0,entropy=0,conf=0,rank=0;
 void observe(const vector<double> &z,int act){
    int r=1;double w=*max_element(z.begin(),z.end()),den=0,m=0;
    for(double a:z){den+=exp(a-w);m+=exp(a-w)*(a-w);r+=a>z[act];}
    count++;hit+=r==1;top3+=r<=3;surprise+=log(den)+w-z[act];
    rank+=r;entropy+=log(den)-m/den;conf+=1/den;
 }
 void dump(int q,int mode){
   if(count)cout<<"error,"<<q<<","<<mode<<","<<count<<","<<hit<<","<<top3<<","<<surprise/count<<","<<rank/count<<","<<entropy/count<<","<<conf/count<<'\n';
 }
};
struct Audit:Planner{
 Money d;
 L offset=0;
 vector<Kernel> individual,allocated;
 Seq index;
 Meter mm[5][3];
 L complete(const Seq&p){
    L a=0;int x=n;
    for(int y:p){a+=d[y][x];x=y;}
    return a+d[n][x];
 }
 double upper(L extra){
    return 100*H/(Q+100000.*(n-1))*exp(Q/H-1.-(offset+extra)/(H*1000.));
 }
 pair<L,L> bounds(int x){
    L best=0,total=0;
    for(int i=0;i<int(index.size());i++){
       int c=index[i];
       best=max(best,individual[c](x,progress[c]));
       total+=allocated[i](x,progress[c]);
    }
    return {best,total};
 }
 void precompute(){
    q.setup(true);prepare();kernels(4);
    assert(exact.solve());
    d.assign(n+1,vector<L>(n+1,limitK));
    offset=L(__int128(L(H))*1000*q.base/(2*capB));
    for(int x=0;x<=n;x++){
       offset+=exact.u[x]+exact.v[x];
       for(int y=0;y<=n;y++)if(exact.cost[x][y]<certmatch::inf){
           L z=exact.cost[x][y]-exact.u[x]-exact.v[y];assert(z>=0&&z<limitK);d[y][x]=z;
       }
    }
    for(int c=0;c<int(members.size());c++) {
       index.push_back(c);individual.emplace_back(c,members[c],axis,d,false);
    }
    stable_sort(index.begin(),index.end(),[&](int a,int b){return individual[a](n,0)>individual[b](n,0);});
    Money rem=d;
    for(int c:index)allocated.emplace_back(c,members[c],axis,rem,true);
    auto [b,v]=bounds(n);
    cout<<"bound,"<<n<<","<<members.size()<<","<<upper(0)<<","<<upper(b)<<","<<upper(v)<<","<<b<<","<<v<<","<<sec()<<"\n";
 }
 void replay(Seq p,int source){
    auto f=eval(p);assert(f.bill<=capB);
    fill(progress.begin(),progress.end(),0);
    L paid=0,total=complete(p);
    double score=100.*(Q+f.arcs.gain)/(Q+100000.*(n-1))*exp(-f.bill/double(capB)-f.arcs.risk/500000.);
    assert(upper(total)+1.e-8>=score);
    int i=n,hits=0,prefs=0;
    Quote::State s;s.start(q);
    for(int t=0;t<=n;t++){
       auto [b,v]=bounds(i);
       assert(paid+max(b,v)<=total);
       hits+=v>b;prefs+=max(b,v)>0;
       if(t==n)break;
       int x=p[t];
       if(!source){
          int due[Max]{},last=n-1,act=-1;
          for(int k=0;k<n;k++)if(!s.seen[k])++due[Hi[k]];
          for(int h=t,v=t;h<n;h++)if((v+=due[h])>h){last=h;break;}
          vector<double> z[3];
          for(int j=0;j<n;j++)if(!s.seen[j]&&Lo[j]<=t&&t<=Hi[j]&&Hi[j]<=last&&(q.past[j]&~s.seen).none()&&a.cost[i][j]<certmatch::inf){
             if(s.value+s.inc[j]>2*capB)continue;
             double loss=H*(s.inc[j]/(2.*capB)+arc[i][j].risk/500000.)-arc[i][j].gain+(a.v[i]-a.v[j])*.001;
             if(j==x)act=z[0].size();
             for(int k=0;k<3;k++)z[k].push_back(-loss/temperature+(k?message(j,k+2):0));
          }
          assert(act>=0);
          if(z[0].size()>1)for(int k=0;k<3;k++)for(int w:{0,1+4*t/n})mm[w][k].observe(z[k],act);
       }
       assert(members[axis[x]][progress[axis[x]]]==x);
       paid+=d[x][i];++progress[axis[x]];s.take(q,x);i=x;
    }
    cout<<"replay,"<<source<<","<<score<<","<<log(double(Q+f.arcs.gain))<<","<<f.arcs.risk/500000.<<","<<f.bill/double(capB)<<","<<total<<","<<prefs<<","<<hits<<","<<upper(total)<<"\n";
 }
};
int main(int argc,char**argv){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 auto r=make_unique<Audit>();cout<<setprecision(13);r->precompute();
 ifstream in(argv[1]);
 for(int t:{0,2,3,4}){
   Seq p(n);for(int &x:p){if(!(in>>x))return 4;--x;}
   r->replay(p,t);
 }
 for(int w=0;w<5;w++)for(int k=0;k<3;k++)r->mm[w][k].dump(w,k+2);
}
