// Optional all-input scheduling backstop for livecut. Leaves previous experiment intact.
#define LIVECUT_NO_MAIN
#include "livecut.cpp"
#undef LIVECUT_NO_MAIN
void backstop(Model&m,bool smith){
 bitset<Max> seen;
 Seq seq;
 for(int t=0;t<n;t++){
    int eligible=-1,last=n-1,due[Max]{};
    if(smith){
       for(int j=0;j<n;j++)if(!seen[j])++due[Hi[j]];
       for(int h=t,k=t;h<n;h++)if((k+=due[h])>h){last=h;break;}
    }
    for(int j=0;j<n;j++)if(!seen[j]&&Lo[j]<=t&&Hi[j]<=last&&(preds[j]&~seen).none()){
       if(eligible<0)eligible=j;
       else{
          L a=smith?flip(job[j],job[eligible]):0;
          if(a>0||(a==0&&tie(Hi[j],j)<tie(Hi[eligible],eligible)))eligible=j;
       }
    }
    if(eligible<0||Hi[eligible]<t)return;
    seq.push_back(eligible);seen.set(eligible);
 }
 m.record(seq);
}
int main(int argc,char **argv){
 AstraTextReader f;if(!f.load()||!f.finish())return 2;
 auto m=make_unique<LiveModel>();
 int mode=argc>1?atoi(argv[1]):1;
 m->period=mode?max(1,(n+23)/24):0;
 m->record(topo);backstop(*m,false);backstop(*m,true);
 int verified=m->valid;
 if(mode!=2&&m->d.make(max(1LL,Q+60000LL*(n-1)),14))m->construct();
 auto&r=m->lift;
 cerr<<"rounds="<<r.rounds<<" fallback="<<verified<<" valid="<<m->valid<<" sec="<<sec()<<"\n";
 if(m->ans.empty())return 3;
 for(int i:m->ans)cout<<i+1<<' ';cout<<'\n';
}
