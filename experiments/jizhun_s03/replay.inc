namespace trace87{
vector<double> tape;
size_t cursor=0;
bool replay;
long long moves,passes;
double total[8]={};
double now(){return chrono::duration<double>(Clock::now().time_since_epoch()).count();}
struct Wall {
 int k;double startTime;
 Wall(int s):k(s),startTime(now()){}
 ~Wall(){total[k]+=now()-startTime;}
};
void init(const char* name,bool read){
 replay=read;
 if(read){
  FILE* f=fopen(name,"rb");assert(f);fseek(f,0,SEEK_END);tape.resize(ftell(f)/sizeof(double));rewind(f);
  size_t nread=fread(tape.data(),sizeof(double),tape.size(),f);assert(nread==tape.size());fclose(f);
 }else tape.reserve(300000);
}
double begin;
void finish(const char* name,uint64_t state){
 double elapsed=now()-begin;
 if(!replay){
  FILE* f=fopen(name,"wb");assert(f);fwrite(tape.data(),sizeof(double),tape.size(),f);fclose(f);
 }else assert(cursor==tape.size());
 cerr<<setprecision(12)<<elapsed<<' '<<tape.size()<<' '<<state<<' '<<moves<<' '<<passes;
 for(double t:total)cerr<<' '<<t;
 cerr<<'\n';
}
}
double sec(){
 using namespace trace87;
 if(replay){if(cursor>=tape.size())abort();return tape[cursor++];}
 double z=chrono::duration<double>(Clock::now()-start).count();
 tape.push_back(z);return z;
}
