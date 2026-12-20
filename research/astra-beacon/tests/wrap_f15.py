import sys,pathlib
p,q=map(pathlib.Path,sys.argv[1:])
s=p.read_text()
s,key=s.rsplit('}int main(){using namespace routing;',1)
assert key.count('if(!yp())')==1
key=key.replace('chase(.92,.089);xG(4.24);chase(4.28,.089);','chase(min(.92,bA-.016),.089);xG(min(4.24,bA-.060));chase(min(4.28,bA-.020),.089);')
assert 'xG(min(4.24' in key
q.write_text(s+'}int main(int argc,char**argv){using namespace routing; if(argc>1)bA=atof(argv[1]); if(argc>2)cM=strtoull(argv[2],nullptr,10);'+key)
