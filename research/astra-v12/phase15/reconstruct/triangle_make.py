from pathlib import Path
here=Path(__file__).resolve().parent
s=(here/'adapt.cpp').read_text().replace('etaScale=.25','etaScale=1.7')
s=s.replace('VD x;', '''VD x;
struct Triple{
 int i,j,k;
};
vector<Triple>tri;
int orient_sign[Max][Max];double correction[Max][Max],probability[Max][Max];
L triangleprice[Max][Max];
L tri_round(double q){if(!isfinite(q))throw overflow_error("tri");return llround(min(q*q,100.)*Scale);}
template<typename Fn> void each(Triple tr,Fn f){f(tr.i,tr.j);f(tr.j,tr.k);f(tr.k,tr.i);}
void separate(){
 vector<pair<double,Triple>> newcuts;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(orient_sign[i][j]){
   for(int k=j+1;k<n;k++)if(orient_sign[i][k]&&orient_sign[j][k]){
      double a=probability[i][j]+probability[j][k]+probability[k][i]-1.;
      if(a<-.045)newcuts.push_back({a,{i,j,k}});
      else if(a>1.045)newcuts.push_back({1.-a,{i,k,j}});
   }
 }
 sort(newcuts.begin(),newcuts.end(),[](auto &x,auto&y){return x.first<y.first;});
 Msk marked[Max];
 for(auto &v:newcuts){
    auto t=v.second;
    if(marked[t.i][t.j]||marked[t.j][t.k]||marked[t.k][t.i])continue;
    each(t,[&](int i,int j){marked[i][j]=marked[j][i]=1;});
    tri.push_back(t);
 }
 dim+=tri.size();x.resize(dim,sqrt(2.e-5));
 cerr<<"cuts "<<newcuts.size()<<" kept "<<tri.size()<<"\x5cn";
}
''')
s=s.replace('  L c=base;', '''  L c=base;
  memset(triangleprice,0,sizeof(triangleprice));
  int tid=ea+2;
  for(auto tr:tri){
    L v=tri_round(x[tid++]);
    c-=v;
    each(tr,[&](int i,int k){
       if(orient_sign[i][k]==1)triangleprice[i][k]-=v;
       else{assert(orient_sign[i][k]==-1);triangleprice[k][i]+=v;c+=v;}
    });
  }
''')
s=s.replace('L h[4];L left=e.inv;','L h[4];L whole=e.inv+triangleprice[i][k],left=whole;').replace('+.25*e.inv','+.25*whole')
s=s.replace('  int z=n+1;\n  for(auto e:pairs){\n    int i=e.i,k=e.k;\n    double off=', '''  memset(correction,0,sizeof(correction));
  int id=ea+2;
  for(auto tr:tri){
    double v=p[id]*p[id];++id;val-=v;
    each(tr,[&](int i,int k){
      if(orient_sign[i][k]==1)correction[i][k]-=v;
      else{correction[k][i]+=v;val+=v;}
    });
  }
  int z=n+1;
  for(auto e:pairs){
    int i=e.i,k=e.k;
    double off= ''').replace('1000.*eta*e.diff/capB-p[z]', '1000.*eta*e.diff/capB+correction[i][k]-p[z]')
s=s.replace('    deta+=1000.*e.diff/capB*avg;', '    probability[i][k]=-avg;probability[k][i]=1.+avg;deta+=1000.*e.diff/capB*avg;')
s=s.replace('  g[ea]=etaScale*deta;', '''  id=ea+2;
  for(auto tr:tri){
     double v=-1.;
     each(tr,[&](int i,int k){v+=probability[i][k];});
     g[id]=2.*p[id]*v;id++;
  }
  g[ea]=etaScale*deta;''')
s=s.replace('#include "lift.inc"',(here/'lift.inc').read_text().replace('   return top/2;', '   return top/2;').replace('   }\n   return top/2;', '''      f<<tri.size()<<"\\n";
      int id=ea+2;
      for(auto t:tri)f<<t.i<<" "<<t.j<<" "<<t.k<<" "<<tri_round(x[id++])<<"\\n";
   }
   return top/2;'''))
s=s.replace(' for(double u:{.003,.0006,.00015,.00004}){',''' for(auto e:pairs)orient_sign[e.i][e.k]=1,orient_sign[e.k][e.i]=-1;
 int phase=0;
 for(double u:{.003,.0006,.00015,.00004,.000012}){
   ++phase;
   if(phase==4){separate();nx.resize(dim);bestx.resize(dim,0.);}
''').replace('  g[ea]=etaScale*deta;','  g[ea]=tau>.002?0.:etaScale*deta;')
s=s.replace('   select(m,6);','   select(m,7);')
(here/'triangle.cpp').write_text(s)
