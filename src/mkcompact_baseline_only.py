from pathlib import Path
code=r'''// IMC 2026 qem_v400_baseline_only - test baseline capture only.
#define _CRT_SECURE_NO_WARNINGS
#define _GNU_SOURCE
#ifndef _WIN32
#include <unistd.h>
#include <sys/wait.h>
#endif
#define QEM_V320_ENTRYPOINT qem_v391_baseline_main
#include "qem_v391.cpp"
#undef QEM_V320_ENTRYPOINT
using VC=vector<char>;
static bool slurp(VC& out){
 out.clear();char tmp[1<<16];size_t n;
 while((n=fread(tmp,1,sizeof(tmp),stdin))>0)out.insert(out.end(),tmp,tmp+n);
 return !out.empty();
}
static bool parse(const VC& buf,PPMesh& m){
 FILE*f=tmpfile();if(!f)return false;
 fwrite(buf.data(),1,buf.size(),f);fflush(f);rewind(f);
 bool ok=pp_read_mesh(f,m);fclose(f);return ok;
}
static bool baseline(const VC& input,PPMesh& out){
#ifdef _WIN32
 FILE*in=tmpfile();if(!in)return false;
 fwrite(input.data(),1,input.size(),in);fflush(in);rewind(in);
 FILE*cap=tmpfile();if(!cap){fclose(in);return false;}
 int si=PP_DUP(PP_FILENO(stdin)),so=PP_DUP(PP_FILENO(stdout));
 bool ok=(si>=0&&so>=0);
 if(ok)ok=(PP_DUP2(PP_FILENO(in),PP_FILENO(stdin))>=0);
 if(ok)ok=(PP_DUP2(PP_FILENO(cap),PP_FILENO(stdout))>=0);
 int rc=-1;if(ok){rc=qem_v391_baseline_main();fflush(stdout);}
 if(si>=0){PP_DUP2(si,PP_FILENO(stdin));PP_CLOSE(si);}
 if(so>=0){PP_DUP2(so,PP_FILENO(stdout));PP_CLOSE(so);}
 fclose(in);if(rc!=0||!ok){fclose(cap);return false;}
 rewind(cap);bool r=pp_read_mesh(cap,out);fclose(cap);return r;
#else
 bool seek_in=lseek(PP_FILENO(stdin),0,SEEK_SET)==0;
 FILE*in=0;
 if(!seek_in){
  in=tmpfile();if(!in)return false;
  fwrite(input.data(),1,input.size(),in);fflush(in);rewind(in);
  if(PP_DUP2(PP_FILENO(in),PP_FILENO(stdin))<0){fclose(in);return false;}
 }
 int po[2];if(pipe(po)<0){if(in)fclose(in);return false;}
 pid_t pid=fork();
 if(pid<0){close(po[0]);close(po[1]);if(in)fclose(in);return false;}
 if(pid==0){
  close(po[0]);if(in)fclose(in);
  PP_DUP2(po[1],PP_FILENO(stdout));close(po[1]);
  qem_v391_baseline_main();fflush(stdout);_exit(0);
 }
 close(po[1]);VC cap;char b[4096];ssize_t n;
 while((n=read(po[0],b,sizeof(b)))>0)cap.insert(cap.end(),b,b+n);
 close(po[0]);int st=0;waitpid(pid,&st,0);if(in)fclose(in);
 if(!WIFEXITED(st)||WEXITSTATUS(st)!=0||cap.empty())return false;
 FILE*rd=fmemopen(cap.data(),cap.size(),"r");
 bool r=pp_read_mesh(rd,out);fclose(rd);return r;
#endif
}
int main(){
 VC input;slurp(input);
 PPMesh orig;if(!parse(input,orig)){fwrite(input.data(),1,input.size(),stdout);return 0;}
 PPMesh base;if(!baseline(input,base)){pp_write(orig);return 0;}
 pp_write(base);return 0;
}
'''
Path('qem_v400_baseline_only.cpp').write_text(code)
print('baseline_only written',len(code))
