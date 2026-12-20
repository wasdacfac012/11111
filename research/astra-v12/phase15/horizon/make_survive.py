from pathlib import Path
d=Path(__file__).parent
s=(d/'baseline.cpp').read_text().replace('double score(Sol s)', '#include "survive.inc"\ndouble score(Sol s)')
s=s.replace('prepare(h,mu);','prepare(h,mu);posterior::learn(Scale/n*posterior::temp,90);')
s=s.replace('ly.setup(t,pos);next.clear();','ly.setup(t,pos);posterior::start(t);next.clear();')
s=s.replace('weight*(pot+ly.delta[b])','weight*(pot+ly.delta[b])+(1.-2*weight)*posterior::evalSuffix(t,b,x)')
s=s.replace('if(!init()||','posterior::variant=argc>5?atoi(argv[5]):0;posterior::temp=argc>6?atof(argv[6]):0.085;\n if(!init()||')
(d/'survive.cpp').write_text(s)
