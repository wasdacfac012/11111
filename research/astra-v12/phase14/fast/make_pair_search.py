from pathlib import Path
d=Path(__file__).resolve().parent
s=(d/'pair.cpp').read_text()
s=s[:s.index('int run(int ac')]+(d/'pair_search.inc').read_text()+s[s.index('int run(int ac'):]
s=s[:s.index(' ifstream f(av[1])')]+''' H=Q+65000*(n-1);
 if(H<10000)return 3;
 L bestP[Max],bestQ[Max];
''' + s[s.index(' cover.build()'):]
s=s[:s.index(' L target=')]+s[s.index(' L upper=inf,first='):]
s=s.replace('if(z<target)throw logic_error("violated dual");','').replace('if(z<upper)upper=z,at=it;','if(z<upper){upper=z;at=it;copy_n(p,n,bestP);copy_n(q,n,bestQ);}')
s=s[:s.index(' L independent=')]+''' if(done==0)return 3;
 copy_n(bestP,n,p);copy_n(bestQ,n,q);
 return search(atof(av[1]),upper);
}
}
int main(int c,char**v){return pairdual::run(c,v);}
'''
(d/'pair_search.cpp').write_text(s)
