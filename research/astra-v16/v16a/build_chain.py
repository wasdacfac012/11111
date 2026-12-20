"""V15a fused_part3 only. No external route, no independent wall allocation."""
from pathlib import Path

def apply(source: str) -> str:
    i = source.index("namespace fused_part3 {")
    j = source.index("namespace fused_part4 {",i)
    part = source[i:j]
    def change(before,after):
        nonlocal part
        assert part.count(before)==1,before
        part=part.replace(before,after)
    change("inline void keep(const Seq&p){\n Sol a=eval(p);","""inline vector<Seq> envelopeParents;
inline bool envelopeRecording=true;
inline void keep(const Seq&p){
 Sol a=eval(p);
 if(envelopeRecording&&a.bill<=capB&&envelopeParents.size()<96&&
    find(envelopeParents.begin(),envelopeParents.end(),p)==envelopeParents.end())
   envelopeParents.push_back(p);""")
    header=Path(__file__).with_name("consensus.hpp").read_text().replace("#pragma once","").replace("LIM=7000000","LIM=1600000")
    code=r"""
namespace consensus {
static void finishEnvelope(double until){
  using namespace routing;
  envelopeRecording=false;
  vector<Seq> pool;
  pool.swap(envelopeParents);
  if(!valid()||pool.size()<2||sec()+.004>=until)return;
  vector<pair<double,int>> order;
  for(int i=0;i<int(pool.size());i++)order.push_back({-eval(pool[i]).util(),i});
  sort(order.begin(),order.end());
  auto g=make_unique<Envelope>();
  // Hard capacities limit address space and avoid double allocation on growth.
  g->val.reserve(LIM); g->code.reserve(LIM); g->off.reserve(LIM+1);
  for(auto [key,i]:order){
    if(sec()+.003>=until)break;
    if(pool[i]==ans)continue;
    auto out=g->solve(ans,pool[i],max(1,Q+bestSol.arcs.gain),1.,until);
    if(!out.empty())keep(out);
  }
}
}
"""
    marker="#ifndef CHECK_BUILD\nint entry(int argc,char**argv){"
    change(marker,header+'\n'+code+'\n'+marker)
    change('   if(!valid())rescue();','''   if(!valid())rescue();
   // All search ledger, forest and dual heaps have already been released.
   // Reuse only the incumbent budget's remaining time.
   try{consensus::finishEnvelope(end-.003);}catch(const bad_alloc&){}''')
    return source[:i]+part+source[j:]
if __name__=='__main__':
    import sys
    text=apply(Path(sys.argv[1]).read_text())
    if '--part3' in sys.argv:
        text='#include <bits/stdc++.h>\n#if defined(__x86_64__)\n#include <immintrin.h>\n#endif\nusing namespace std;\n'+text[text.index('namespace fused_part3 {'):text.index('vector<int> invoke(double budget',text.index('namespace fused_part3 {'))]+'''
}
int main(int argc,char**argv){
  using namespace fused_part3;
  routing::AstraTextReader input;
  if(!input.load()||!input.finish())return 2;
  int code=entry(argc,argv);
  if(!code)for(int x:routing::ans)cout<<x+1<<" ";
  cout<<"\\n";
  return code;
}
'''
    Path(sys.argv[2]).write_text(text)
