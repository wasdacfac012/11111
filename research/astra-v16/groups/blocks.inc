// Four slots per factor. Tasks recycling a slot have disjoint lifetimes.
constexpr int nib=4, Dq=16;
struct Factor {
 alignas(64) float p[Dq];
};
static vector<Factor> energy;
static int ngroup;
int index(int layer,int end,int g){return (layer*colcount+end)*ngroup+g;}
void exactGroup(const vector<double>& x){
 ngroup=(colcount+3)/4;
 energy.resize(n*colcount*ngroup);
 alignas(64) static Factor state[2][W],nextrow[W];
 for(int t=0;t<n;t++){
    auto&s=layer[t];
    for(int a=0;a<(int)s.idx.size();a++){
       int b=pos[s.idx[a]];
       base[t][b]=-temp*log(max(1.e-90,s.back[a]));
       EACH(it,y,alive[t])price[t][b][y]=y==b?0:-x[slot[t][y]];
    }
 }
 for(int g=0;g<ngroup;g++){
   const int shift=4*g;
   for(int t=n-1;t>=0;t--){
     auto &s=layer[t];auto now=state[t%2],next=state[1-t%2];
     int end=(due[t]>>shift)&15,active=(alive[t]>>shift)&15;
     if(t==n-1){
        for(int i:s.idx)for(int m=0;m<16;m++)
          now[pos[i]].p[m]=(m&active)==0;
     }else{
        const int born=(newbit[t+1]>>shift)&15;
        auto &d=layer[t+1];
        for(int j:d.idx){
           int h=pos[j],choose=(h>>2)==g?1<<(h&3):0;
           for(int m=0;m<16;m++){
              int rem=(m&active)|born;
              nextrow[h].p[m]=((m&end)||(choose&&!(rem&choose)))?0:next[h].p[rem^choose];
           }
        }
        double maxv=0;
        for(int i:s.idx){
           auto&v=now[pos[i]];
           double den=0;
           fill_n(v.p,16,0.f);
           for(int k=0;k<(int)d.idx.size();k++){
               int j=d.idx[k];double w=e[i][j]*u[j]*d.back[k];
               den+=w;
           }
           if(den>0)for(int k=0;k<(int)d.idx.size();k++){
              int j=d.idx[k];
              float q=e[i][j]*u[j]*d.back[k]/den;
              auto &r=nextrow[pos[j]];
              for(int m=0;m<16;m++)v.p[m]+=q*r.p[m];
           }
           maxv=max(maxv,(double)*max_element(v.p,v.p+16));
        }
        if(maxv>0)for(int i:s.idx)for(float&v:now[pos[i]].p)v=float(v/maxv);
     }
     for(int i:s.idx){
        int b=pos[i],clear=(b>>2)==g?1<<(b&3):0;
        auto &q=energy[index(t,b,g)];
        for(int m=0;m<16;m++)
           q.p[m]=-temp*log(max(1.e-25f,now[b].p[m&~clear]));
     }
   }
 }
}
void mergeGroup(int t){
 EACH(it,b,alive[t])for(int a=0;a<ly.k;a++){
   auto &lo=energy[index(t,b,a*2)];
   if(a*2+1<ngroup){
      auto &hi=energy[index(t,b,a*2+1)];
      for(int i=0;i<256;i++)lookup[b][a][i]+=lo.p[i&15]+hi.p[i>>4];
   }else for(int i=0;i<256;i++)lookup[b][a][i]+=lo.p[i&15];
 }
}
