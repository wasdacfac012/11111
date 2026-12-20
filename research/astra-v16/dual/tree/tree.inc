    // A family of primitive loops in the nonterminal minor. Repetitions of
    // each representative are included through -log(1-product).
    static constexpr int LC=4;
    struct Loop {
       int l,node[LC];
       float coef,gap;
       bool alive(const Mask &m)const{
          for(int k=0;k<l;++k)if(!m.has(node[k]))return false;
          return true;
       }
    };
    vector<Loop> cycles[M];
    float reference[M];
    void buildMinor(){
       int order[LC];
       for(int i=0;i<=n;++i){
          cycles[i].clear();startFlow.eta[i]=1;
          reference[i]=startFlow.out[i];
       }
       int count=0;
       auto recurse=[&](auto&&self,int l,double prob)->void{
          int i=order[l-1];
          if(l>=2){
             double z=prob*pairmass[i][order[0]]/reference[i];
             if(z>=.002){
                z=min(z,.999);
                Loop t{};t.l=l;t.gap=-log1p(-z);t.coef=z/(1-z);
                for(int k=0;k<l;++k)t.node[k]=due[order[k]];
                for(int k=0;k<l;++k){
                   int j=order[k];cycles[j].push_back(t);startFlow.eta[j]+=t.coef;
                }
                ++count;
             }
          }
          if(l==LC)return;
          for(auto e:outflow[i]){
              int j=e.x;if(j<=order[0]||j==n)continue;
              double w=prob*e.w/reference[i];
              if(w<.002)continue;
              bool good=true;for(int k=1;k<l;++k)if(order[k]==j)good=false;
              if(good){order[l]=j;self(self,l+1,w);}
          }
       };
       for(int i=0;i<n;++i){order[0]=i;recurse(recurse,1,1.);}
#ifdef TRACE
       double mass=0;for(int i=0;i<n;++i)mass+=startFlow.eta[i]-1.;
       cerr<<"loops "<<count<<" slope "<<mass<<endl;
#endif
    }
    inline float reduced(int pos,int j,const Mask &m)const{
       auto&v=r0[pos];
       float c=v.in[j],ans=logf(c)-eps*(c-1.f);
       for(auto&e:inflow[j])
          ans+=v.eta[e.x]*logf(max(1.e-7f,1.f-e.w*c/v.out[e.x]));
       for(auto&t:cycles[j])if(t.alive(m)){
          float delta=1;
          for(int a=0;a<t.l;++a){
              int i=bydue[t.node[a]];
              delta*=v.in[i]*reference[i]/(v.out[i]-pairmass[i][j]*c);
          }
          ans+=t.gap+t.coef*logf(max(delta,1.e-25f));
       }
       return ans;
    }
