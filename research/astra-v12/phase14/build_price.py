from pathlib import Path
d=Path(__file__).resolve().parent
s=(d.parent/'phase13/AstraChainResource_single.cpp').read_text()
s=s[s.index('#define main astra_joint_old_main'):s.index('int run(int argc,char**argv){\n AstraTextReader input;')]
(d/'AstraPrice.cpp').write_text('// V14. Integer support envelope and exact residual search. Standalone.\n'+s+(d/'price_main.inc').read_text())
