from pathlib import Path
d=Path(__file__).parent
s=(d/'group.cpp').read_text()
s=s.replace('vector<uint32_t>ptr;ptr.reserve(n*maxwidth);','vector<uint32_t>ptr;int offset[Max];ptr.reserve(n*maxwidth);')
s=s.replace('next.reserve(maxwidth*colcount);','next.reserve(maxwidth*4);')
s=s.replace('vector<State> other;','offset[t]=ptr.size();vector<State> other;')
s=s.replace('int(ptr.size())-1','int(other.size())')
s=s.replace('path[j]=ptr[i]&511;i=int(ptr[i]>>9)-1;', 'auto v=ptr[offset[j]+i];path[j]=v&511;i=int(v>>9)-1;')
s=s[:s.index(' int width=argc')] + ''' double ts=argc>1?atof(argv[1]):3.97;
 int width=argc>2?atoi(argv[2]):40000;
 posterior::variant=0;posterior::temp=.085;
 if(!init()||width>50000||width<=0)return 3;
 bool done=false;
 try{
   bool start=run(600,max(1.,Q+65000.*(n-1)),1,0,ts*.22);
   double H=best.empty()?max(1.,Q+65000.*(n-1)):max(1,Q+eval(best).arcs.gain);
   posterior::temp=.085; if(sec()+.28<ts)done=run(width,H,1,0,ts);
 }catch(const exception& ex){cerr<<ex.what()<<" ";}
''' + s[s.index(' cerr<<setprecision(12)'):]
(d/'cold.cpp').write_text(s)
