// Adapter for the stage_wrapper seedplain CLI, only for future *new* development
// portfolios; not part of the frozen B candidate.
// Usage: AstraHoleTimed SECONDS SEED LIVE_WITNESS
#define main astra_holes_cli
#include "AstraHoleExact.cpp"
#undef main
int main(int argc,char**argv){
    if(argc!=4)return 2;
    char* a[]={argv[0],argv[3],argv[1],argv[2],nullptr};
    return astra_holes_cli(4,a);
}
