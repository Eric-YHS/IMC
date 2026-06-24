// input-tmpfile-only wrapper test
#define _CRT_SECURE_NO_WARNINGS
#define QEM_V320_ENTRYPOINT qem_v391_baseline_main
#include "qem_v391.cpp"
#undef QEM_V320_ENTRYPOINT
#include <vector>
#include <cstdio>
using namespace std;
int main(){
 vector<char> input; char tmp[1<<16]; size_t n;
 while((n=fread(tmp,1,sizeof(tmp),stdin))>0) input.insert(input.end(),tmp,tmp+n);
 FILE*in=tmpfile(); fwrite(input.data(),1,input.size(),in); fflush(in); rewind(in);
 int si=PP_DUP(PP_FILENO(stdin));
 if(si>=0) PP_DUP2(PP_FILENO(in),PP_FILENO(stdin));
 qem_v391_baseline_main();
 if(si>=0){ PP_DUP2(si,PP_FILENO(stdin)); PP_CLOSE(si); }
 fclose(in); return 0;
}
