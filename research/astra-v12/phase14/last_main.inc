// Exact integer scalar score for a tangent at the incumbent quality.
// Numerator m and denominator d of multiplier are small (1 <= d <= m <= 4096).
constexpr Z DEN=1024,MINUS=-(Z(1)<<124);
using Scores=array<Z,K>;
vector<Scores> scores;vector<uint16_t> stamps;vector<unsigned char> tr;
Z gain[Max][Max];Z factor;
Z residual[Max][K];bool seenClass[Max][K];
unsigned long long visits=0,classes=0,offered=0,legal=0,won=0;
int passes=0,done=0,unresolved=-1;
bool useTrace=false;
Z peakExcess=0;
string dec(Z x){if(x<0)return "-"+dec(-x);string s;do{s+=char('0'+x%10);x/=10;}while(x);reverse(s.begin(),s.end());return s;}
Seq recoverAlt(int depth,int idx,int last,const Seq& incumbent){
 Seq p=incumbent;P q=decode(idx,depth);
 for(int t=depth;t;--t){
    int a=(tr[position(idx,t)]>>(2*last))&3;
    if(q[last]<=0)throw logic_error("trace depth");
    p[t-1]=chains[last][--q[last]];if(last!=k-1)idx-=stride[last];last=a;
 }
 return p;
}
Z scalar(const Seq& p){
 auto e=eval(p);if(e.bill>=INF)throw logic_error("bad reconstruction");
 Z z=-factor*(e.bill-fixedBill);for(int i=1;i<n;++i)z+=gain[p[i-1]][p[i]];return z;
}
// Save all alternative classes at the reference layers. A class fixes a
// complete suffix AND a different endpoint of the visited prefix.
bool pass(const Seq&w,const Sol&e,L m){
 const L H=Q+e.arcs.gain;if(!H||m<DEN||m>4096)return false;
 ++passes;
 factor=Z(500000)*H*m;
 for(int i=0;i<=n;++i)for(int j=0;j<n;++j)
    gain[i][j]=(Z(500000)*arc[i][j].gain-Z(H)*arc[i][j].risk)*capB*DEN;
 // value of the incumbent (without fixed bill) under multiplier 1, minus
 // the greatest possible extra Lagrange credit of a feasible competitor.
 Z limit=(Z(500000)*e.arcs.gain-Z(H)*e.arcs.risk)*capB*DEN
      -Z(500000)*H*(DEN*(e.bill-fixedBill)+(m-DEN)*(capB-fixedBill));
 L outputs[Max]{};int indices[Max]{};Z tail[Max]{};
 for(int t=1;t<=n;++t){
    int j=w[t-1],a=own[j];outputs[t]=outputs[t-1]+job[j].tok;
    indices[t]=indices[t-1]+(a==k-1?0:stride[a]);
 }
 for(int t=n-1;t>0;--t){
    // tail[t] excludes the bridge into w[t] and includes its bill.
    tail[t]=tail[t+1]-factor*outputs[t]*job[w[t]].fee+(t+1<n?gain[w[t]][w[t+1]]:0);
 }
 fill(stamps.begin(),stamps.end(),0);stamps[0]=1;scores[0].fill(MINUS);scores[0][0]=0;
 Z nextResidual[Max][K]{};bool present[Max][K]{};
 for(int t=1;t<=n;++t){
  if(sec()>deadline)return false;
  for(auto it=rows[t].rbegin();it!=rows[t].rend();++it){
   const Row&r=*it;P q=decode(r.first+r.count-1,t);
   for(int h=r.count-1;h>=0;--h,--q[k-2],++q[k-1]){
    if(((++visits)&65535)==0&&sec()>deadline)return false;
    int idx=r.first+h;L output=0;int endpoint[K]{};
    for(int a=0;a<k;++a){output+=pref[a][q[a]];endpoint[a]=q[a]?chains[a][q[a]-1]:n;}
    Scores val;val.fill(MINUS);unsigned char ptr=0;
    for(int a=0;a<k;++a)if(q[a]){
      int prev=idx-(a==k-1?0:stride[a]);if(stamps[prev]!=t)continue;
      int j=endpoint[a],old=q[a]>=2?chains[a][q[a]-2]:n;
      Z b=MINUS;int pc=0;
      if(t==1)b=0;
      else for(int c=0;c<k;++c)if(scores[prev][c]!=MINUS){
        Z z=scores[prev][c]+gain[c==a?old:endpoint[c]][j];
        if(z>b){b=z;pc=c;}
      }
      if(b!=MINUS){val[a]=b-factor*(output-job[j].tok)*job[j].fee;ptr|=pc<<(2*a);}
    }
    scores[idx]=val;stamps[idx]=t+1;
    if(useTrace)tr[offsets[t]+r.off+h]=ptr;
    if(idx==indices[t]){
      for(int a=0;a<k;++a)if(val[a]!=MINUS&&a!=own[w[t-1]]){
        Z alt=val[a]+tail[t]+(t<n?gain[endpoint[a]][w[t]]:0);
        nextResidual[t][a]=alt-limit;present[t][a]=true;
        if(useTrace&&alt>limit){
           Seq p=recoverAlt(t,idx,a,w);if(scalar(p)!=alt)throw logic_error("class score");
           ++offered;if(eval(p).bill<=capB)++legal;if(offer(p))++won;
        }
      }
    }
   }
  }
  if(stamps[indices[t]]!=t+1||scores[indices[t]][own[w[t-1]]]==MINUS)throw logic_error("lost reference prefix");
 }
 ++done;classes=0;unresolved=0;peakExcess=MINUS;
 for(int t=1;t<=n;++t)for(int a=0;a<k;++a){
   if(done>1&&present[t][a]!=seenClass[t][a])throw logic_error("class invariant");
   if(!present[t][a])continue;
   ++classes;
   if(!seenClass[t][a]||nextResidual[t][a]<residual[t][a])residual[t][a]=nextResidual[t][a];
   seenClass[t][a]=true;
   unresolved+=residual[t][a]>0;peakExcess=max(peakExcess,residual[t][a]);
 }
 return true;
}
int lastRun(int argc,char**argv){
 if(argc<3)return 2;
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 if(n==1&&!Q)Q=1;
 deadline=stod(argv[1]);
 if(string(argv[2])=="-")warm();else{ifstream f(argv[2]);Seq w(n);for(int&i:w){if(!(f>>i)||i<1||i>n)return 2;--i;}string s;if(f>>s)return 2;offer(w);}
 if(best.empty())return 3;
 Seq w=best;auto e=eval(w);cover();bool exact=k==1;
 if(k>=2&&k<=K&&makeGeometry()){
   size_t bytes=size_t(grid)*(sizeof(Scores)+sizeof(uint16_t));
   for(auto&r:rows)bytes+=r.capacity()*sizeof(Row);
   if(bytes<(189ULL<<20)){
    scores.resize(grid);stamps.resize(grid);
    if(bytes+offsets[n+1]<(192ULL<<20)){useTrace=true;tr.resize(offsets[n+1]);}
    vector<L> prices={1024,2048,4096,1536,1280,1152,1088,1056,1040,1032,1028,1026,1025};
    if(argc>3){prices.clear();for(int i=3;i<argc;++i)prices.push_back(stoll(argv[i]));}
    for(L m:prices){
       if(!pass(w,e,m))break;
       if(unresolved==0){exact=true;break;}
       if(won||sec()>deadline-.03)break;
    }
   }
 }
 if(exact)best=w;
 for(int j:best)cout<<j+1<<" ";cout<<"\n";
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(18)<<"{\"chains\":"<<k<<",\"passes\":"<<passes<<",\"completed\":"<<done<<",\"visits\":"<<visits
 <<",\"classes\":"<<classes<<",\"unresolved\":"<<unresolved<<",\"excess\":\""<<dec(peakExcess)<<"\",\"offered\":"<<offered
 <<",\"legal\":"<<legal<<",\"won\":"<<won<<",\"trace\":"<<useTrace<<",\"initial\":"<<value(e)<<",\"result\":"<<value(eval(best))
 <<",\"exact_reference\":"<<exact<<",\"time\":"<<sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<"}\n";
 return 0;
}
}
int main(int argc,char**argv){try{return astra_rolling::lastRun(argc,argv);}catch(exception&e){cerr<<e.what()<<'\n';return 4;}}
