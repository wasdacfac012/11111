// Independent-clocks projected poset DP. The two teams can advance freely;
// their within-team prefix disruptions are coupled by one transferable allowance.
#define CROSS_WARM_ONLY
#define main unused_cross
#include "cross.cpp"
#undef main
namespace crossing {
struct Side{
 int group,next[Max],q[Max][K],size;
 unsigned m;U need[Max][Max];
 void init(unsigned mask){
    m=mask; size=0;
    for(int x:p)if(mask>>chain[x]&1){
      next[size]=chain[x];copy(q[size],q[size]+k,q[size+1]);q[++size][chain[x]]++;
    }
    next[size]=-1;
    for(int t=0;t<=size;t++)for(int x=0;x<n;x++){
       U w=0;for(int j=0;j<k;j++)if(mask>>j&1)w|=U(clamp(pred[x][j]+3-q[t][j],0,7))<<(4*j);
       need[t][x]=w;
    }
 }
}L,R;
struct ProgramShift {int8_t offset[K];U word=origin; int16_t nxt[K][K];unsigned can[K];};
ProgramShift blueprint[257];
int D=0;
void pattern(unsigned A,unsigned B){
 D=1;unordered_map<U,int> ids;ids[origin]=0;
 for(unsigned U0:{A,B})for(int a=0;a<k;a++)if(U0>>a&1)for(int b=0;b<k;b++)if(a!=b&&(U0>>b&1)){
   auto&s=blueprint[D];s=ProgramShift{};
   s.word+=(U(1)<<(4*a))-(U(1)<<(4*b));s.offset[a]=1;s.offset[b]=-1;ids[s.word]=D++;
 }
 for(int j=0;j<D;j++)for(int c=0;c<k;c++){
   auto&s=blueprint[j];s.can[c]=0;
   for(int a=0;a<k;a++){
     auto it=ids.find(s.word+(U(1)<<(4*a))-(U(1)<<(4*c)));
     if(it!=ids.end()){s.nxt[c][a]=it->second;s.can[c]|=1U<<a;}
     else s.nxt[c][a]=-1;
   }
 }
}
int firstMask=-1,maxGap=0,maxDrift=0,arr[Max],failed=0;
bool project(unsigned m,double deadline){
 int h=max(1,Q+val.arcs.gain);
 if(sec()>deadline)return false;
 for(int j=0;j<n;j++){
   for(int i=0;i<=n;i++)W0[j][i]=500000LL*arc[i][j].gain-I64(h)*arc[i][j].risk;
   fill(pred[j],pred[j]+k,0);
   for(int v:pre[j])pred[j][chain[v]]=max(pred[j][chain[v]],1+order[v]);
 }
 L.init(m);R.init((1U<<k)-1-m);pattern(L.m,R.m);
 if(firstMask<0){firstMask=m;for(int j=0;j<n;j++)arr[j]=m>>chain[j]&1;}
 size_t memory=size_t(L.size+1)*(R.size+1)*D*k;
 if(memory>133UL*1024*1024)return false;
 unique_ptr<unsigned char[]> history(new unsigned char[memory]);
 auto idAt=[&](int i,int j,int s,int z){return (((i*(R.size+1)+j)*D+s)*k+z);};
 int width=(L.size+1)*D;
 vector<Cell> F(width),G(width);vector<int> active{0},fresh;
 F[0].mask=1;F[0].v[0]=0;F[0].last[0]=n;F[0].tokens=0;
 for(int t=0;t<n;t++){
    if(sec()>deadline)return false;
    fresh.clear();cells+=active.size();
    for(int sid:active){
       int i=sid/D,j=t-i,g=sid-i*D;
       auto &s=blueprint[g];auto &src=F[sid];
       int c=L.next[i],d=R.next[j];
       unsigned mask=(c<0?0:s.can[c])|(d<0?0:s.can[d]);
       while(mask){
          int z=__builtin_ctz(mask);mask&=mask-1;
          int now=L.q[i][z]+R.q[j][z]+s.offset[z];
          if(now>=length[z])continue;
          int x=C[z][now];
          if(Lo[x]>t||Hi[x]<t||(((s.word|signs)-(L.need[i][x]|R.need[j][x]))&signs)!=signs)continue;
          unsigned old=src.mask;W best=neg;int choice=-1;auto *w=W0[x];arcs+=__builtin_popcount(old);
          while(old){
             int a=__builtin_ctz(old);old&=old-1;
             W cand=src.v[a]+W(w[src.last[a]])*capB;
             if(cand>best){best=cand;choice=a;}
          }
          int side=m>>z&1,r=i+side,q=j+1-side,ng=s.nxt[side?c:d][z],nid=r*D+ng;
          Cell&dst=G[nid];
          if(!dst.mask){fresh.push_back(nid);dst.tokens=src.tokens+job[x].tok;}
          dst.mask|=1U<<z;dst.last[z]=x;
          dst.v[z]=best-W(h)*500000*(src.tokens*job[x].fee);
          history[idAt(r,q,ng,z)]=choice;states++;
       }
       src.mask=0;
    }
    active.swap(fresh);F.swap(G);
 }
 if(active.size()!=1||active[0]!=L.size*D)throw logic_error("end");
 const auto &end=F[L.size*D];double best=raw(val);Seq bestp;W top=neg;unsigned mask=end.mask;
 while(mask){
    int z=__builtin_ctz(mask);mask&=mask-1;W target=end.v[z];top=max(top,target);
    int i=L.size,j=R.size,g=0;Seq q(n);
    for(int t=n-1;t>=0;t--){
       int cnt=L.q[i][z]+R.q[j][z]+blueprint[g].offset[z];
       q[t]=C[z][cnt-1];int prior=history[idAt(i,j,g,z)];
       int c=(m>>z&1)?L.next[--i]:R.next[--j];
       g=blueprint[g].nxt[z][c];z=prior;
    }
    auto e=eval(q);if(e.bill==INF||target!=scalar(e,h,1))throw logic_error("illegal trace");
    if(raw(e)>best+1e-12){best=raw(e);bestp=move(q);}
 }
 lastGain=top-scalar(val,h,1);if(!passes)firstGain=lastGain;passes++;
 if(lastGain<0)throw logic_error("identity");
 if(!bestp.empty()){
   int pos[Max];for(int i=0;i<n;i++)pos[p[i]]=i;
   Mask A,B;int drift=0;
   for(int i=0;i<n;i++){
      span=max(span,abs(i-pos[bestp[i]]));moved+=p[i]!=bestp[i];
      A.set(p[i]);B.set(bestp[i]);maxGap=max(maxGap,int((A&~B).count()));
      drift+=int(m>>chain[p[i]]&1)-int(m>>chain[bestp[i]]&1);maxDrift=max(maxDrift,abs(drift));
   }
   wins++;val=eval(bestp);p=move(bestp);
 }
 return true;
}
int startTwin(int argc,char**argv){
 if(argc<4)return 2;
 AstraTextReader in;if(!in.load()||!in.finish())return 2;if(n==1&&Q==0)Q=1;
 ifstream w(argv[3]);int x;while(w>>x)p.push_back(x-1);val=eval(p);if(val.bill>capB)return 3;
 double before=raw(val),limit=atof(argv[1]);makecover();int origK=k;
 mt19937_64 rng(strtoull(argv[2],nullptr,10));
 int tries=argc>4?atoi(argv[4]):16;
 if(k>=2)for(int r=0;r<tries&&sec()<limit-.02;r++){
   if(origK>K){
     k=min(origK,14);fill(length,length+k,0);
     for(int v:p){int j=chain[v]=rng()%k;order[v]=length[j];C[j][length[j]++]=v;}
   }
   Seq Z(k);iota(Z.begin(),Z.end(),0);shuffle(Z.begin(),Z.end(),rng);
   unsigned m=0;for(int j=0;j<k/2;j++)m|=1U<<Z[j];
   if(!project(m,limit-.012)){failed++;break;}
 }
 string side;for(int j=0;j<n;j++)side+=char('0'+arr[j]);
 cerr<<setprecision(14)<<"{\"before\":"<<before<<",\"after\":"<<raw(val)<<",\"complete\":"<<(failed?0:1)<<",\"wall\":"<<sec()<<",\"wins\":"<<wins<<",\"calls\":"<<passes<<",\"k\":"<<origK<<",\"D\":"<<D<<",\"cells\":"<<cells<<",\"states\":"<<states<<",\"arcs\":"<<arcs<<",\"changed\":"<<moved<<",\"span\":"<<span<<",\"cross\":"<<maxGap<<",\"drift\":"<<maxDrift<<",\"first_gain\":\""<<asstr(firstGain)<<"\",\"last_gain\":\""<<asstr(lastGain)<<"\",\"side\":\""<<side<<"\"}\n";
 for(int i=0;i<n;i++)cout<<p[i]+1<<(i+1==n?'\n':' ');return 0;
}
}
int main(int argc,char**argv){return crossing::startTwin(argc,argv);}
