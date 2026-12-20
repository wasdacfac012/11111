   // Exact polynomial convolution of count laws and its reverse derivative.
   // Coordinates y=id(b,j) enumerate all real and exhausted chain heads.
   float countLaw[N][D]{},mail[N][D]{};
   struct Rank{
      alignas(64) float prefix[K+1][N],slot[N][N],gate[N][N],tmp[N],adj[N],scale[N];
      int len[K+1],chain[K],k;
      int version=1;
      void source(const Potential& d,int x){
         k=0;len[0]=1;prefix[0][0]=1;
         for(int a=0;a<d.m;++a)if(a!=d.axis[x]){
            chain[k]=a;
            int r=d.l[a],w=len[k],width=w+r;
            auto out=prefix[k+1],prev=prefix[k];fill_n(out,width,0);
            for(int j=0;j<=r;++j){
               float u=d.countLaw[x][d.id(a,j)];
               if(!u)continue;
               for(int h=0;h<w;++h)out[h]+=u*prev[h];
            }
            len[++k]=width;
         }
      }
      void send(Potential& d,int x,bool fix){
         auto cc=d.countLaw[x];
         copy_n(gate[x]+d.rank[x],len[k],adj);
         for(int r=k-1;r>=0;--r){
             const int b=chain[r],w=len[r];
             float *f=prefix[r];
             fill_n(tmp,w,0);
             float sum=0,val[R];
             for(int j=0;j<=d.l[b];++j){
                int id=d.id(b,j);float p=cc[id],z=0;
                if(p){
                   #pragma GCC ivdep
                   for(int h=0;h<w;++h){
                      z+=f[h]*adj[h+j];
                      tmp[h]+=p*adj[h+j];
                   }
                }
                sum+=p*z;val[j]=z;
             }
             copy_n(tmp,w,adj);
             if(!fix||sum<1.e-25f)continue;
             for(int j=0;j<=d.l[b];++j){
                int id=d.id(b,j);
                float logmsg=logf(clamp(val[j]/sum,.02f,15.f));
                d.mail[x][id]=.5f*(d.mail[x][id]+d.opt.thermal*logmsg);
             }
         }
      }
      void solve(Potential& d,int epoch){
         if(epoch==0)fill_n(scale,n,1.f);
         for(int x=0;x<n;++x){
            for(int b=0;b<d.m;++b)if(b!=d.axis[x]){
               float z=0;
               for(int j=0;j<=d.l[b];++j){
                  int id=d.id(b,j);
                  float &p=d.countLaw[x][id];
                  p*=expf(-d.mail[x][id]/d.opt.thermal);z+=p;
               }
               for(int j=0;j<=d.l[b];++j){
                  auto&p=d.countLaw[x][d.id(b,j)];
                  p=z>0?p/z:1.f/(d.l[b]+1);
               }
            }
            source(d,x);
            fill_n(slot[x],n,0);
            copy_n(prefix[k],len[k],slot[x]+d.rank[x]);
            for(int t=d.low[x];t<=d.high[x];++t)slot[x][t]=max(slot[x][t],1.e-20f);
         }
         float col[N];
         for(int sweep=0;sweep<5;++sweep){
            fill_n(col,n,0);
            if(version==2){
               // Condition each ordered chain jointly on strictly increasing
               // positions. Prefix and suffix contexts both omit task x itself.
               for(int b=0;b<d.m;++b){
                  fill_n(adj,n,1);
                  for(int j=0;j<d.l[b];++j){
                     int x=d.at[b][j];float z=0;
                     for(int t=0;t<n;++t){
                        float g=t>=d.low[x]&&t<=d.high[x]?adj[t]*scale[t]:0;
                        gate[x][t]=g;tmp[t]=z;z+=g*slot[x][t];
                     }
                     for(int t=0;t<n;++t)adj[t]=tmp[t]/max(z,1.e-30f);
                  }
                  fill_n(adj,n,1);
                  for(int j=d.l[b]-1;j>=0;--j){
                     int x=d.at[b][j];float z=0;
                     for(int t=n-1;t>=0;--t){
                        gate[x][t]*=adj[t];
                        float g=t>=d.low[x]&&t<=d.high[x]?adj[t]*scale[t]:0;
                        tmp[t]=z;z+=g*slot[x][t];
                     }
                     for(int t=0;t<n;++t)adj[t]=tmp[t]/max(z,1.e-30f);
                  }
               }
            }
            for(int x=0;x<n;++x){
               float row=0;
               if(version!=2){
                  fill_n(gate[x],n,0);
                  for(int t=d.low[x];t<=d.high[x];++t)gate[x][t]=scale[t];
               }
               for(int t=d.low[x];t<=d.high[x];++t)row+=gate[x][t]*slot[x][t];
               float w=1/max(row,1.e-24f);
               for(int t=d.low[x];t<=d.high[x];++t)col[t]+=w*gate[x][t]*slot[x][t];
            }
            if(sweep<4)for(int t=0;t<n;++t){
               float z=version==2?.22f:.75f;
               scale[t]=clamp(scale[t]*expf(-z*logf(clamp(col[t],.1f,10.f))),1.e-4f,1.e4f);
            }
         }
         for(int x=0;x<n;++x){source(d,x);send(d,x,true);}
#ifdef LIMITWORK
         float dev=0;for(int j=0;j<n;++j)dev+=abs(col[j]-1);
         cerr<<"epoch="<<epoch<<" defect="<<dev/n<<"\n";
#endif
      }
   };
