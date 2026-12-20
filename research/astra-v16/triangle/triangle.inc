// Joint continuation potential of three chains. Pair terms are subtracted
// exactly; the correction vanishes at the common final state.
struct TripleField {
 struct Tile{
   int a=-1,b=-1,c=-1,s=0,r=0;
   vector<float> value;
   int id(int i,int j,int k)const{return i*s+j*r+k;}
   int point(const Cut&q)const{return id(q.p[a],q.p[b],q.p[c]);}
 };
 struct Step{int group=-1,offset=0;};
 vector<Tile> tiles;Step step[K];
 struct Line{float head[3];float best;};
 float root=0;
 template<int DIM>
 static Tile fit(const Potential&d,int a,int b,int c=-1){
    int ax[3]={a,b,c},len[3]={d.l[a],d.l[b],DIM==3?d.l[c]:0};
    Tile v;v.a=a;v.b=b;v.c=c;v.r=len[2]+1;v.s=(len[1]+1)*v.r;
    int off[]={v.s,v.r,1},size=v.s*(len[0]+1);
    vector<Line> dp(size);
    v.value.resize(size);
    for(int i=len[0];i>=0;i--)for(int j=len[1];j>=0;j--)for(int k=len[2];k>=0;k--){
       int pos=v.id(i,j,k),q[3]={i,j,k};
       int h[3]={d.at[a][i],d.at[b][j],DIM==3?d.at[c][k]:n};
       auto &row=dp[pos];float u=Bad;
       for(int ii=0;ii<DIM;ii++){
          int x=h[ii];float z=Bad;
          if(x<n){
             float base=0;
             for(int jj=0;jj<DIM;jj++)if(jj!=ii){
                int t=h[jj],b0=ax[jj];
                if(d.tau[x][t]>=Forbidden*.5f){base=Bad;break;}
                base+=d.vertex[x][b0].phi[d.group[b0][q[jj]]]-d.tau[x][t];
             }
             if(base>Bad*.5f){
                int to=pos+off[ii];auto &next=dp[to];
                if(to==size-1)z=base;
                else for(int jj=0;jj<DIM;jj++){
                  if(next.head[jj]<=Bad*.5f)continue;
                  int y=ii==jj?d.after[x]:h[jj];
                  float w=d.bonus[x][y]*((ii==jj)?DIM-1:1);
                  z=max(z,base+w+next.head[jj]);
                }
             }
          }
          row.head[ii]=z;u=max(u,z);
       }
       row.best=v.value[pos]=pos==size-1?0:u;
    }
    return v;
 }
 static Tile correction(const Potential&d,int a,int b,int c){
    Tile v=fit<3>(d,a,b,c);
    auto ab=fit<2>(d,a,b),ac=fit<2>(d,a,c),bc=fit<2>(d,b,c);
    for(int i=0;i<=d.l[a];i++)for(int j=0;j<=d.l[b];j++)for(int k=0;k<=d.l[c];k++){
       float &p=v.value[v.id(i,j,k)];
       if(p<Bad*.5f){p=0;continue;}
       float diff=p-(ab.value[ab.id(i,j,0)]+ac.value[ac.id(i,k,0)]+bc.value[bc.id(j,k,0)]);
       assert(diff<.05f);
       p=min(0.f,diff);
    }
    return v;
 }
 void setup(const Potential&d,int phase,double stop){
    // Pack disjoint triples with strong shared head competition.
    float pair[K][K]{};
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(d.axis[i]!=d.axis[j]){
        float w=d.bonus[i][j];
        pair[d.axis[i]][d.axis[j]]+=w;pair[d.axis[j]][d.axis[i]]+=w;
    }
    vector<tuple<float,int,int,int>> choices;
    for(int a=0;a<d.m;a++)for(int b=0;b<a;b++)for(int c=0;c<b;c++){
       float p=pair[a][b]+pair[a][c]+pair[b][c];
       int m=(a*43+b*29+c*89+phase*37)%101;
       choices.emplace_back(p*(1+m*.0015f),a,b,c);
    }
    sort(choices.rbegin(),choices.rend());
    for(auto [p,a,b,c]:choices){
       if(step[a].group!=-1||step[b].group!=-1||step[c].group!=-1)continue;
       if(sec()>stop)break;
       if(1LL*(d.l[a]+1)*(d.l[b]+1)*(d.l[c]+1)>650000)continue;
       int g=tiles.size();auto v=correction(d,a,b,c);
       root+=v.value[0];
       step[a]={g,v.s};step[b]={g,v.r};step[c]={g,1};
       tiles.push_back(move(v));
    }
 }
 float delta(const Cut&q,int a)const{
    const auto&z=step[a];
    if(z.group<0)return 0;
    auto &v=tiles[z.group];int x=v.point(q);
    return v.value[x+z.offset]-v.value[x];
 }
};
