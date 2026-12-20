from pathlib import Path
s=Path('verifyshuffle.cpp').read_text()
s=s.replace('#include "shuffle.hpp"\nusing namespace interlace16;', '#include "release.hpp"\nusing namespace release16;using I=Exact;')
s=s.replace('   n=3+r()%6;', '   n=5+r()%4;')
s=s.replace('   for(int i=0;i<n;i++){', '   for(int i=0;i<n;i++)post[i].clear();\n   for(int i=0;i<n;i++){',1)
s=s.replace('pre[x].push_back(y);','pre[x].push_back(y);post[y].push_back(x);')
i=s.index('   Mask g;');j=s.index(' }\n cout<<"tests=',i)
s=s[:i]+'''   auto run=[&](auto& d,int D){
     vector<Seq> c(D);
     int key[Max];vector<int> axes(n);
     for(int i=0;i<n;i++)axes[i]=i<D?i:r()%D;
     shuffle(axes.begin(),axes.end(),r);
     for(int i=0;i<n;i++){
       key[ref[i]]=axes[i];c[axes[i]].push_back(ref[i]);
     }
     int H=Q+eval(ref).arcs.gain;
     d.init(c,ref,(1u<<(D-1))-1);
     auto ans=d.solve(H);assert(d.complete);
     I opt=-(I(1)<<124);Seq p(n);iota(p.begin(),p.end(),0);
     do{
       ++orders;
       Sol a=eval(p);if(a.bill==INF)continue;
       ++legal;
       bool ok=true;int pos[K]{};
       for(int x:p)if(c[key[x]][pos[key[x]]++]!=x){ok=false;break;}
       if(!ok)continue;
       ++admit;
       opt=max(opt,scalar(a,H));
     }while(next_permutation(p.begin(),p.end()));
     assert(opt==d.optimum&&opt==scalar(eval(ans),H));
     states+=d.reachable;labels+=d.arrivals;++checked;
     if(ans!=ref)++unseen;
     hit+=eval(ans).bill<=capB;
   };
   if(test%2){Subspace<4> d;run(d,4);}else{Subspace<5>d;run(d,5);}
'''+s[j:]
Path('verifyrelease.cpp').write_text(s)
