// Pass-through: copy input to output, no simplification
// Score should be 0 (V'=V, CR=0)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
using namespace std;

static vector<char> buf;
int main(){
    buf.clear();buf.reserve(1<<27);char tmp[1<<16];size_t n;
    while((n=fread(tmp,1,sizeof(tmp),stdin))>0)buf.insert(buf.end(),tmp,tmp+n);
    fwrite(buf.data(),1,buf.size(),stdout);
    return 0;
}
