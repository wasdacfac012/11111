from pathlib import Path
import sys
def apply(src):
 a=src.index('void learn(double tau,int its)',src.index('namespace horizon {'))
 src=src[:a]+Path(__file__).with_name('blocks.inc').read_text()+'\n'+src[a:]
 p=src.index(' static float A[2][W][Max];',a)
 q=src.index('\n}\nvoid start(int t)',p)
 src=src[:p]+' exactGroup(x);'+src[q:]
 k='ly.setup(t,pos);posterior::start(t);'
 assert src.count(k)==1
 return src.replace(k,k+'posterior::mergeGroup(t);')
def single(s,base):
 s=s[s.index('namespace horizon {'):s.index('namespace warm_single {',s.index('namespace horizon {'))]
 return '#define main oldjoint\n'+base+'\n#undef main\n'+s+'''
int main(int argc,char**argv){
 using namespace routing;
 AstraTextReader f;if(!f.load()||!f.finish())return 2;
 if(!horizon::init())return 3;
 double end=atof(argv[1]);
 horizon::posterior::temp=.085;
 bool done=horizon::run(atoi(argv[2]),max(1.,Q+65000.*(n-1)),1,0,end);
 cerr<<done<<" "<<setprecision(12)<<horizon::high<<" "<<horizon::expansions<<" "<<sec()<<endl;
 for(int i:horizon::best)cout<<i+1<<" ";cout<<endl;
 return done?0:1;
}
'''
if __name__=='__main__':
 s=Path(sys.argv[1]).read_text()
 if 'base' not in sys.argv:s=apply(s)
 if 'all' not in sys.argv:s=single(s,(Path(__file__).parent.parent/'validation/AstraJoint.cpp').read_text())
 Path(sys.argv[2]).write_text(s)
