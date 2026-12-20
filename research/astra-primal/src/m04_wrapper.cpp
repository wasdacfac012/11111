#define main legacy_main_unused
#include LEGACY_SOURCE
#undef main
int main(int argc,char**argv){
 using namespace routing;
 if(argc>1)bA=atof(argv[1]);
 if(argc>2)cM=strtoull(argv[2],nullptr,10);
 if(!readProblem()) return 3;
 search();
 if(!za&&!settled()&&au.aw<=aB)chase(bA-.016,be?.143:bh?.071:.089);
 if(zE.empty())zE=cY;
 if(zE.size()!=size_t(n))return 4;
 for(int i=0;i<n;i++)printf("%d%c",zE[i]+1,i+1==n?'\n':' ');
}
