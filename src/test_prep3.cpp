#define _CRT_SECURE_NO_WARNINGS
#define TEST_PREP3
#include "qem_v400.cpp"

static bool slurp_stdin(VC&out){
  out.clear();char tmp[1<<16];size_t n;
  while((n=fread(tmp,1,sizeof(tmp),stdin))>0)out.insert(out.end(),tmp,tmp+n);
  return !out.empty();
}

int main(int argc,char**argv){
  VC buf;if(!slurp_stdin(buf)){fprintf(stderr,"slurp fail\n");return 1;}
  PPMesh m;
  if(!parse(buf,m)){fprintf(stderr,"parse fail\n");return 1;}
  fprintf(stderr,"input %zu v %zu f\n",m.p.size(),m.f.size());
  PPMesh out;
  float eps=argc>1?(float)atof(argv[1]):5e-5f;
  if(prep3(m,out,eps,64)){
    fprintf(stderr,"prep3 ok: %zu v %zu f\n",out.p.size(),out.f.size());
    pp_write(out);
  }else{
    fprintf(stderr,"prep3 failed\n");
    pp_write(m);
  }
  return 0;
}
