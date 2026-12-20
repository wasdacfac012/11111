"""Generate harness-only M04 with deadline & seed CLI. Original GitHub source is not written."""
from pathlib import Path
p=Path(__file__).resolve().parent
src=(p/'baseline_jizhun_M04.cpp').read_text()
old='int main(){using namespace routing;if(!readProblem())return 0;'
new='int main(int argc,char**argv){using namespace routing;if(argc>2)bA=std::atof(argv[2]);if(argc>3)cM=std::strtoull(argv[3],nullptr,10);if(!readProblem())return 0;'
assert src.count(old)==1
(p/'baseline_M04_instrumented.cpp').write_text(src.replace(old,new))

# Repository's complete V10 from experiment/astra-v10, distinct from the
# nine-branch experimental V10 in V11's attached records.
src=(p/'baseline_Astra_V10.cpp').read_text()
assert src.count(old)==1
(p/'baseline_V10_instrumented.cpp').write_text(src.replace(old,new))
