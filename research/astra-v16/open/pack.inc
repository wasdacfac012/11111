    struct Slab{
       int a,b,c,dy,dx;
       vector<float> f;
       int id(const Cut&q)const{return q.p[a]*dx+q.p[b]*dy+q.p[c];}
    };
    struct Part{int id=0,inc=0;};
    vector<Slab> slabs;
    vector<Part> part[K];
    posterior::Junction<N> markov;
    float change(const Cut&q,int a)const{
        float g=0;
        for(auto e:part[a]){
           const auto& box=slabs[e.id];
           int i=box.id(q);
           g+=box.f[i+e.inc]-box.f[i];
        }
        return g;
    }
    void pack(double until){
       if(m<3)return;
       markov.boundary(n);
       double affinity[K][K]{};
       for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(axis[x]!=axis[y]){
          int a=axis[x],b=axis[y];
          affinity[a][b]+=projected[x][y];
          affinity[b][a]+=projected[x][y];
       }
       struct Item{int a,b,c;double weight;};
       vector<Item> options;
       for(int a=0;a<m;a++)for(int b=0;b<a;b++)for(int c=0;c<b;c++)
          options.push_back({a,b,c,affinity[a][b]+affinity[a][c]+affinity[b][c]});
       sort(options.begin(),options.end(),[](const Item&x,const Item&y){return x.weight>y.weight;});
       bool used[K][K]{};
       int cells=0;
       for(auto [a,b,c,w]:options){
          if(used[a][b]||used[a][c]||used[b][c])continue;
          int size=(l[a]+1)*(l[b]+1)*(l[c]+1);
          if(size>500000||cells+size>2300000)continue;
          if(sec()>=until-.08)break;
          double z=markov.fit(n,l[a],l[b],l[c],at[a],at[b],at[c]);
          if(z<=0)continue;
          used[a][b]=used[a][c]=used[b][c]=true;
          cells+=size;
          Slab block{a,b,c,l[c]+1,(l[c]+1)*(l[b]+1),{}};
          block.f.resize(size);
          for(int i=0;i<size;i++)block.f[i]=opt.thermal*opt.proj*log(max(1.e-80,markov.tail[i]));
          int id=slabs.size();
          part[a].push_back({id,block.dx});part[b].push_back({id,block.dy});part[c].push_back({id,1});
          slabs.push_back(move(block));
       }
#ifdef LIMITWORK
       cerr<<"packed="<<slabs.size()<<" cells="<<cells<<" logZ="<<markov.logprob<<" elapsed="<<sec()<<"\n";
#endif
    }
