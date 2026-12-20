"""Build complete V16c + gap profile, or the mature-only comparison harness."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parent
s=(root/'../../v16c/Astra_V16c.cpp').read_text()
if 'short' in sys.argv:
 a=s.index('namespace warm_v10r')
 b=s.index('// Single-process research driver',a)
 c=s.index(' using namespace warm_v10r;',s.index('void mature('))
 d=s.index(' if(!zE.empty())take(zE);',c)
 s=s[:s.index('// AstraJoint.')]+(root/'../common.hpp').read_text()+s[a:b]+'''
int main(int argc,char**argv){
 routing::AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 double budget=3.97-routing::sec();uint64_t seed=15076213;
'''+s[c:d].replace(' if(champion.lo>=0)bs(champion.p);','')+'''
 if(au.aw>aB)return 3;
 for(int x:zE)cout<<x+1<<" ";
 cout<<"\\n";cerr<<routing::sec()<<"\\n";return 0;
}
'''
if 'base' not in sys.argv:
 a=s.index('namespace warm_v10r')
 s=s[:a]+(root/'profile.hpp').read_text()+(root/'insert.hpp').read_text()+s[a:]
 b=s.index(' if(!za&&!YW()&&au.aw<=aB&&yy()<bA-.035)chase(')
 s=s[:b]+'''
 if(!za&&!be&&!bh&&!YW()&&au.aw<=aB&&yy()+.30<bA){
   S proposal;
   double a=yy();bool profiled=gap_profile::apply(zE,bP,XB,Xr,routing::sec()+.22,proposal);
   if(!proposal.empty())bs(proposal);
   cerr<<"gap_profile "<<profiled<<' '<<yy()-a<<"\\n";
 }
'''+s[b:]
Path(sys.argv[1]).write_text(s)
