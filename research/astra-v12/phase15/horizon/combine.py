from pathlib import Path
d=Path(__file__).parent
s=Path('phase14/fused.cpp').read_text()
a=(d/'cold.cpp').read_text()
a=a[a.index('namespace horizon'):a.index('int main(')].replace('#include "survive.inc"',(d/'survive.inc').read_text())
a=a[:a.index('struct ArcInfo')] +a[a.index('const double Scale='):]
a=a[:a.index(' struct Term')] +a[a.index(' void setup('):]
a=a.replace('m=0;\n   EACH','EACH')
a=a[:a.index('   for(int i=0;i<n;i++)if(Hi[i]>=t)')]+a[a.index(' }\n inline double extra'):]
a=a[:a.index(' inline float potential')]+a[a.index('}ly;'):]
a=a.replace('double weight,','double /* legacyWeight */,')
a+='''\n#undef EACH
namespace horizon {
bool applies(){
 if(n<=64||!init())return false;
 __int128 worst=fixedBill;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
  I64 d=job[i].tok*job[j].fee,u=job[j].tok*job[i].fee;
  worst+=preds[j][i]||Hi[i]<=Lo[j]?d:preds[i][j]||Hi[j]<=Lo[i]?u:max(d,u);
 }
 return worst<=capB;
}
void candidate(double limit){
 int width=40000;
 posterior::variant=0;posterior::temp=.085;
 try{
   run(600,max(1.,Q+65000.*(n-1)),1,0,min(.66,limit*.22));
   if(best.empty())return;
   double H=max(1,Q+eval(best).arcs.gain);
   posterior::temp=.085;
   if(sec()+.40<limit)run(width,H,1,0,limit);
 }catch(const exception& e){cerr<<"horizon "<<e.what()<<"\\n";}
}
}
'''
s=s.replace('namespace warm_single {',a+'\nnamespace warm_single {')
s=s.replace(' if(!proof){\n  double reserve=0;', ''' if(!proof&&width>16&&limit>=1.4&&horizon::applies()){
    horizon::candidate(limit-.13);
    if(!horizon::best.empty()&&take(horizon::best))mode="survival";
 }
 if(!proof&&mode!="survival"){
  double reserve=0;''')
s='// Astra V15a. Trial with conditional passage probabilities on structurally narrow windows.\n'+s
Path('phase15/survival.cpp').write_text(s)
