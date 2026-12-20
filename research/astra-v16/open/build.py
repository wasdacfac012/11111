from pathlib import Path
src=Path('../../scratch/Astra_research/comparison_sources/V15a_survival.cpp').read_text()
src=src[src.index('// Standalone full-window branch.'):];src=src[:src.index('vector<int> invoke')]
top='#include <bits/stdc++.h>\n'
main='''
int main(int argc,char**argv){
 routing::AstraTextReader input;
 if(!input.load()||!input.finish())return 2;
 char label[]="auto", time[]="4.05",seed[]="15076213";
 char* v[]={argv[0],label,argc>1?argv[1]:time,argc>2?argv[2]:seed};
 int code=entry(4,v);
 if(!code)for(int j:ans)cout<<j+1<<' ';
 cout<<'\\n';
 cerr<<setprecision(13)<<100.*exp(bestSol.util())/max(1.,Q+100000.*(n-1))<<' '<<sec()<<'\\n';
 return code;
}
'''
pos='    bool run(int width,int k,double stop,double mix=0.){'
src=src.replace(pos,Path('peel.inc').read_text()+pos)
src=src.replace('m->run(width,k,deadline-.020)','m->peel(width,k,deadline-.020)')
Path('peel.cpp').write_text(top+src+main)
