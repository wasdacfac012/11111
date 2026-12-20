from pathlib import Path
s=Path('switch.cpp').read_text()
s=s.replace('}\n#ifndef SELFTEST',Path('pair.inc').read_text()+'\n}\n#ifndef SELFTEST')
s=s.replace('make_unique<DP>','make_unique<PairDP>')
s=s.replace('fill_n(v.lam,v.k,1.);','''int flavor=step%6;
    v.pressure(flavor%3);
    fill_n(v.lam,v.k,flavor<3?1.:8.);''')
s=s.replace('v.inverse();double bill=v.run(rng);','v.inverse();double bill=v.decide(rng);')
Path('pair.cpp').write_text(s)
