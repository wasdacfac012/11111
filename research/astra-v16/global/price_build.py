from pathlib import Path
import sys
p=Path(__file__).with_name("prices.inc").read_text()
src=Path(sys.argv[1]).read_text()
src=src[src.index('#elif ASTRA_PART == 3')+len('#elif ASTRA_PART == 3'):src.index('#elif ASTRA_PART == 4')]
src=src.replace('// Section memory.hpp',p+'\nint usePrice=0;\n// Section memory.hpp')
src=src.replace('   unique_ptr<Forest> previous;','   unique_ptr<Forest> previous;\n   unique_ptr<Scarcity> scarcity[2];')
src=src.replace('      f->compile(d);','''      if(usePrice&&phase>0&&((usePrice>>reverse)&1)&&sec()<until-.15){
         if(!scarcity[reverse]){scarcity[reverse]=make_unique<Scarcity>();scarcity[reverse]->solve(d,until-.09);}
         if(scarcity[reverse]->valid)scarcity[reverse]->apply(*f,d);
      }
      f->compile(d);''')
src=src.replace('   Options o;\n   configure(o,argc,argv);','   Options o;\n   configure(o,argc,argv);\n   usePrice=argc>3?atoi(argv[3]):0;')
src=src.replace('   return writeBest()?0:1;', '   cerr<<setprecision(14)<<points(bestSol)<<" "<<sec()<<"\\n";\n   return writeBest()?0:1;')
Path(sys.argv[2]).write_text(src)
