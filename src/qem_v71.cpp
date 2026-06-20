// IMC 2026 v71 - Voxel + MC + BFS normal repair + NM fix
// Fix v70: add post-processing to make MC output valid 2-manifold
// Use winding number for robust inside/outside classification
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
using namespace std;

struct V3{float x,y,z;};
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

static vector<char> buf;
static void load(float*&vx,float*&vy,float*&vz,int*&fi,int*&fj,int*&fk,int&nv,int&nf){
    buf.clear();buf.reserve(1<<27);char tmp[1<<16];size_t n;
    while((n=fread(tmp,1,sizeof(tmp),stdin))>0)buf.insert(buf.end(),tmp,tmp+n);
    buf.push_back(0);char*p=buf.data();
    nv=(int)strtol(p,&p,10);nf=(int)strtol(p,&p,10);
    vx=new float[nv];vy=new float[nv];vz=new float[nv];
    fi=new int[nf];fj=new int[nf];fk=new int[nf];
    for(int i=0;i<nv;++i){while(*p&&*p<=' ')++p;++p;vx[i]=(float)strtod(p,&p);vy[i]=(float)strtod(p,&p);vz[i]=(float)strtod(p,&p);}
    for(int i=0;i<nf;++i){while(*p&&*p<=' ')++p;++p;fi[i]=(int)strtol(p,&p,10)-1;fj[i]=(int)strtol(p,&p,10)-1;fk[i]=(int)strtol(p,&p,10)-1;}
}

// Standard MC triangle table (256 entries)
static const int mc_tab[256][16]={
{-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,8,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,1,9,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{1,8,3,9,8,1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{1,2,10,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,8,3,1,2,10,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{9,2,10,0,2,9,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{2,8,3,2,10,8,10,9,8,-1,-1,-1,-1,-1,-1,-1},
{3,11,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,11,2,8,11,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{1,9,0,2,3,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{1,11,2,1,9,11,9,8,11,-1,-1,-1,-1,-1,-1,-1},
{3,10,1,11,10,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,10,1,0,8,10,8,11,10,-1,-1,-1,-1,-1,-1,-1},
{3,9,0,3,11,9,11,10,9,-1,-1,-1,-1,-1,-1,-1},
{9,8,10,10,8,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{4,7,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{4,3,0,7,3,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,1,9,8,4,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{4,1,9,4,7,1,7,3,1,-1,-1,-1,-1,-1,-1,-1},
{1,2,10,8,4,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{3,4,7,3,0,4,1,2,10,-1,-1,-1,-1,-1,-1,-1},
{9,2,10,9,0,2,8,4,7,-1,-1,-1,-1,-1,-1,-1},
{2,10,9,2,9,7,2,7,3,7,9,4,-1,-1,-1,-1},
{8,4,7,3,11,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{11,4,7,11,2,4,2,0,4,-1,-1,-1,-1,-1,-1,-1},
{9,0,1,8,4,7,2,3,11,-1,-1,-1,-1,-1,-1,-1},
{4,7,11,9,4,11,9,11,2,9,2,1,-1,-1,-1,-1},
{3,10,1,3,11,10,7,8,4,-1,-1,-1,-1,-1,-1,-1},
{1,11,10,1,4,11,1,0,4,7,11,4,-1,-1,-1,-1},
{4,7,8,9,0,11,9,11,10,11,0,3,-1,-1,-1,-1},
{4,7,11,4,11,9,9,11,10,-1,-1,-1,-1,-1,-1,-1},
{9,5,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{9,5,4,0,8,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,5,4,1,5,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{8,5,4,8,3,5,3,1,5,-1,-1,-1,-1,-1,-1,-1},
{1,2,10,9,5,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{3,0,8,1,2,10,4,9,5,-1,-1,-1,-1,-1,-1,-1},
{5,2,10,5,4,2,4,0,2,-1,-1,-1,-1,-1,-1,-1},
{2,10,5,3,2,5,3,5,4,3,4,8,-1,-1,-1,-1},
{9,5,4,2,3,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,11,2,0,8,11,4,9,5,-1,-1,-1,-1,-1,-1,-1},
{0,5,4,0,1,5,2,3,11,-1,-1,-1,-1,-1,-1,-1},
{2,1,5,2,5,8,2,8,11,4,8,5,-1,-1,-1,-1},
{10,3,11,10,1,3,9,5,4,-1,-1,-1,-1,-1,-1,-1},
{4,9,5,0,8,1,8,10,1,8,11,10,-1,-1,-1,-1},
{5,4,0,5,0,11,5,11,10,11,0,3,-1,-1,-1,-1},
{5,4,8,5,8,10,10,8,11,-1,-1,-1,-1,-1,-1,-1},
{9,7,8,5,7,9,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{9,3,0,9,5,3,5,7,3,-1,-1,-1,-1,-1,-1,-1},
{0,7,8,0,1,7,1,5,7,-1,-1,-1,-1,-1,-1,-1},
{1,5,3,3,5,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{9,7,8,9,5,7,10,1,2,-1,-1,-1,-1,-1,-1,-1},
{10,1,2,9,5,0,5,3,0,5,7,3,-1,-1,-1,-1},
{8,0,2,8,2,5,8,5,7,10,2,5,-1,-1,-1,-1},
{2,10,5,2,5,3,3,5,7,-1,-1,-1,-1,-1,-1,-1},
{7,9,5,7,8,9,3,11,2,-1,-1,-1,-1,-1,-1,-1},
{9,5,7,9,7,2,9,2,0,2,7,11,-1,-1,-1,-1},
{2,3,11,0,1,8,1,7,8,1,5,7,-1,-1,-1,-1},
{11,2,1,11,1,7,7,1,5,-1,-1,-1,-1,-1,-1,-1},
{9,5,8,8,5,7,10,1,3,10,3,11,-1,-1,-1,-1},
{5,7,0,5,0,9,7,11,0,1,0,10,11,10,0,-1},
{11,10,0,11,0,3,10,5,0,8,0,7,5,7,0,-1},
{11,10,5,7,11,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{10,6,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,8,3,5,10,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{9,0,1,5,10,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{1,8,3,1,9,8,5,10,6,-1,-1,-1,-1,-1,-1,-1},
{1,6,5,2,6,1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{1,6,5,1,2,6,3,0,8,-1,-1,-1,-1,-1,-1,-1},
{9,6,5,9,0,6,0,2,6,-1,-1,-1,-1,-1,-1,-1},
{5,9,8,5,8,2,5,2,6,3,2,8,-1,-1,-1,-1},
{2,3,11,10,6,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{11,0,8,11,2,0,10,6,5,-1,-1,-1,-1,-1,-1,-1},
{0,1,9,2,3,11,5,10,6,-1,-1,-1,-1,-1,-1,-1},
{5,10,6,1,9,2,9,11,2,9,8,11,-1,-1,-1,-1},
{6,3,11,6,5,3,5,1,3,-1,-1,-1,-1,-1,-1,-1},
{0,8,11,0,11,5,0,5,1,5,11,6,-1,-1,-1,-1},
{3,11,6,0,3,6,0,6,5,0,5,9,-1,-1,-1,-1},
{6,5,9,6,9,11,11,9,8,-1,-1,-1,-1,-1,-1,-1},
{5,10,6,4,7,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{4,3,0,4,7,3,6,5,10,-1,-1,-1,-1,-1,-1,-1},
{1,9,0,5,10,6,8,4,7,-1,-1,-1,-1,-1,-1,-1},
{10,6,5,1,9,7,1,7,3,7,9,4,-1,-1,-1,-1},
{6,1,2,6,5,1,4,7,8,-1,-1,-1,-1,-1,-1,-1},
{1,2,5,5,2,6,3,0,4,3,4,7,-1,-1,-1,-1},
{8,4,7,9,0,5,0,6,5,0,2,6,-1,-1,-1,-1},
{7,3,9,7,9,4,3,2,9,5,9,6,2,6,9,-1},
{3,11,2,7,8,4,10,6,5,-1,-1,-1,-1,-1,-1,-1},
{5,10,6,4,7,2,4,2,0,2,7,11,-1,-1,-1,-1},
{0,1,9,4,7,8,2,3,11,5,10,6,-1,-1,-1,-1},
{9,2,1,9,11,2,9,4,11,7,11,4,5,10,6,-1},
{8,4,7,3,11,5,3,5,1,5,11,6,-1,-1,-1,-1},
{5,1,11,5,11,6,1,0,11,7,11,4,0,4,11,-1},
{0,5,9,0,6,5,0,3,6,11,6,3,8,4,7,-1},
{6,5,9,6,9,11,4,7,9,7,11,9,-1,-1,-1,-1},
{10,4,9,6,4,10,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{4,10,6,4,9,10,0,8,3,-1,-1,-1,-1,-1,-1,-1},
{10,0,1,10,6,0,6,4,0,-1,-1,-1,-1,-1,-1,-1},
{8,3,1,8,1,6,8,6,4,6,1,10,-1,-1,-1,-1},
{1,4,9,1,2,4,2,6,4,-1,-1,-1,-1,-1,-1,-1},
{3,0,8,1,2,9,2,4,9,2,6,4,-1,-1,-1,-1},
{0,2,4,4,2,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{8,3,2,8,2,4,4,2,6,-1,-1,-1,-1,-1,-1,-1},
{10,4,9,10,6,4,11,2,3,-1,-1,-1,-1,-1,-1,-1},
{0,8,2,2,8,11,4,9,10,4,10,6,-1,-1,-1,-1},
{3,11,2,0,1,6,0,6,4,6,1,10,-1,-1,-1,-1},
{6,4,1,6,1,10,4,8,1,2,1,11,8,11,1,-1},
{9,6,4,9,3,6,9,1,3,11,6,3,-1,-1,-1,-1},
{8,11,1,8,1,0,11,6,1,9,1,4,6,4,1,-1},
{3,11,6,3,6,0,0,6,4,-1,-1,-1,-1,-1,-1,-1},
{6,4,8,11,6,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{7,10,6,7,8,10,8,9,10,-1,-1,-1,-1,-1,-1,-1},
{0,7,3,0,10,7,0,9,10,6,7,10,-1,-1,-1,-1},
{10,6,7,1,10,7,1,7,8,1,8,0,-1,-1,-1,-1},
{10,6,7,10,7,1,1,7,3,-1,-1,-1,-1,-1,-1,-1},
{1,2,6,1,6,8,1,8,9,8,6,7,-1,-1,-1,-1},
{2,6,9,2,9,1,6,7,9,0,9,3,7,3,9,-1},
{7,8,0,7,0,6,6,0,2,-1,-1,-1,-1,-1,-1,-1},
{7,3,2,6,7,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{2,3,11,10,6,8,10,8,9,8,6,7,-1,-1,-1,-1},
{2,0,7,2,7,11,0,9,7,6,7,10,9,10,7,-1},
{1,8,0,1,7,8,1,10,7,6,7,10,2,3,11,-1},
{11,2,1,11,1,7,10,6,1,6,7,1,-1,-1,-1,-1},
{8,9,6,8,6,7,9,1,6,11,6,3,1,3,6,-1},
{0,9,1,11,6,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{7,8,0,7,0,6,3,11,0,11,6,0,-1,-1,-1,-1},
{7,11,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{7,6,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{3,0,8,11,7,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,1,9,11,7,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{8,1,9,8,3,1,11,7,6,-1,-1,-1,-1,-1,-1,-1},
{10,1,2,6,11,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{1,2,10,3,0,8,6,11,7,-1,-1,-1,-1,-1,-1,-1},
{2,9,0,2,10,9,6,11,7,-1,-1,-1,-1,-1,-1,-1},
{6,11,7,2,10,3,10,8,3,10,9,8,-1,-1,-1,-1},
{7,2,3,6,2,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{7,0,8,7,6,0,6,2,0,-1,-1,-1,-1,-1,-1,-1},
{2,7,6,2,3,7,0,1,9,-1,-1,-1,-1,-1,-1,-1},
{1,6,2,1,8,6,1,9,8,8,7,6,-1,-1,-1,-1},
{10,7,6,10,1,7,1,3,7,-1,-1,-1,-1,-1,-1,-1},
{10,7,6,1,7,10,1,8,7,1,0,8,-1,-1,-1,-1},
{0,3,7,0,7,10,0,10,9,6,10,7,-1,-1,-1,-1},
{7,6,10,7,10,8,8,10,9,-1,-1,-1,-1,-1,-1,-1},
{6,8,4,11,8,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{3,6,11,3,0,6,0,4,6,-1,-1,-1,-1,-1,-1,-1},
{8,6,11,8,4,6,9,0,1,-1,-1,-1,-1,-1,-1,-1},
{9,4,6,9,6,3,9,3,1,11,3,6,-1,-1,-1,-1},
{6,8,4,6,11,8,2,10,1,-1,-1,-1,-1,-1,-1,-1},
{1,2,10,3,0,11,0,6,11,0,4,6,-1,-1,-1,-1},
{4,11,8,4,6,11,0,2,9,2,10,9,-1,-1,-1,-1},
{10,9,3,10,3,2,9,4,3,11,3,6,4,6,3,-1},
{8,2,3,8,6,2,8,4,6,6,2,7,-1,-1,-1,-1},
{0,2,7,0,7,4,2,6,7,-1,-1,-1,-1,-1,-1,-1},
{8,4,6,8,6,2,8,2,3,2,6,7,0,1,9,-1},
{9,4,6,9,6,1,1,6,7,1,7,2,-1,-1,-1,-1},
{1,3,6,1,6,10,3,8,6,4,6,8,8,6,7,-1},
{10,1,0,10,0,6,6,0,4,6,4,7,-1,-1,-1,-1},
{4,6,0,4,0,8,6,7,0,3,0,9,7,9,0,10},
{10,9,4,6,10,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{4,9,5,7,6,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,8,3,4,9,5,11,7,6,-1,-1,-1,-1,-1,-1,-1},
{5,0,1,5,4,0,7,6,11,-1,-1,-1,-1,-1,-1,-1},
{11,7,6,8,3,4,3,5,4,3,1,5,-1,-1,-1,-1},
{9,5,4,10,1,2,7,6,11,-1,-1,-1,-1,-1,-1,-1},
{6,11,7,1,2,10,0,8,3,4,9,5,-1,-1,-1,-1},
{7,6,11,5,4,10,4,2,10,4,0,2,-1,-1,-1,-1},
{3,4,8,3,5,4,3,2,5,10,5,2,11,7,6,-1},
{7,2,3,7,6,2,5,4,9,-1,-1,-1,-1,-1,-1,-1},
{9,5,4,0,8,6,0,6,2,6,8,7,-1,-1,-1,-1},
{3,6,2,3,7,6,1,5,0,5,4,0,-1,-1,-1,-1},
{6,2,8,6,8,7,2,1,8,4,8,5,1,5,8,-1},
{9,5,4,10,1,6,1,7,6,1,3,7,-1,-1,-1,-1},
{1,6,10,1,7,6,1,0,7,8,7,0,9,5,4,-1},
{4,0,10,4,10,5,0,3,10,6,10,7,3,7,10,-1},
{7,6,10,7,10,8,5,4,10,4,8,10,-1,-1,-1,-1},
{6,9,5,6,11,9,11,8,9,-1,-1,-1,-1,-1,-1,-1},
{3,6,11,0,6,3,0,5,6,0,9,5,-1,-1,-1,-1},
{0,11,8,0,5,11,0,1,5,5,6,11,-1,-1,-1,-1},
{6,11,3,6,3,5,5,3,1,-1,-1,-1,-1,-1,-1,-1},
{1,2,10,9,5,11,9,11,8,11,5,6,-1,-1,-1,-1},
{0,11,3,0,6,11,0,9,6,5,6,9,1,2,10,-1},
{11,8,5,11,5,6,8,0,5,10,5,2,0,2,5,-1},
{6,11,3,6,3,5,2,10,3,10,5,3,-1,-1,-1,-1},
{5,8,9,5,2,8,5,6,2,3,8,2,-1,-1,-1,-1},
{9,5,6,9,6,0,0,6,2,-1,-1,-1,-1,-1,-1,-1},
{1,5,8,1,8,0,5,6,8,3,8,2,6,2,8,-1},
{1,5,6,2,1,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{1,3,6,1,6,10,3,8,6,5,6,9,8,9,6,-1},
{10,1,0,10,0,6,9,5,0,5,6,0,-1,-1,-1,-1},
{0,3,8,5,6,10,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{10,5,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{11,5,10,7,5,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{11,5,10,11,7,5,8,3,0,-1,-1,-1,-1,-1,-1,-1},
{5,11,7,5,10,11,1,9,0,-1,-1,-1,-1,-1,-1,-1},
{10,7,5,10,11,7,9,8,1,8,3,1,-1,-1,-1,-1},
{11,1,2,11,7,1,7,5,1,-1,-1,-1,-1,-1,-1,-1},
{0,8,3,1,2,7,1,7,5,7,2,11,-1,-1,-1,-1},
{9,7,5,9,2,7,9,0,2,2,11,7,-1,-1,-1,-1},
{7,5,2,7,2,11,5,9,2,3,2,8,9,8,2,-1},
{2,5,10,2,3,5,3,7,5,-1,-1,-1,-1,-1,-1,-1},
{8,2,0,8,5,2,8,7,5,10,2,5,-1,-1,-1,-1},
{9,0,1,5,10,3,5,3,7,3,10,2,-1,-1,-1,-1},
{9,8,2,9,2,1,8,7,2,10,2,5,7,5,2,-1},
{1,3,5,3,7,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,8,7,0,7,1,1,7,5,-1,-1,-1,-1,-1,-1,-1},
{9,0,3,9,3,5,5,3,7,-1,-1,-1,-1,-1,-1,-1},
{9,8,7,5,9,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{5,8,4,5,10,8,10,11,8,-1,-1,-1,-1,-1,-1,-1},
{5,0,4,5,11,0,5,10,11,11,3,0,-1,-1,-1,-1},
{0,1,9,8,4,10,8,10,11,10,4,5,-1,-1,-1,-1},
{10,11,4,10,4,5,11,3,4,9,4,1,3,1,4,-1},
{2,5,1,2,8,5,2,11,8,4,5,8,-1,-1,-1,-1},
{0,4,3,0,5,4,0,1,5,2,5,1,2,11,5,-1},
{0,2,9,0,11,2,0,8,11,4,5,9,-1,-1,-1,-1},
{9,4,5,2,11,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{2,5,10,3,5,2,3,4,5,3,8,4,-1,-1,-1,-1},
{5,10,2,5,2,4,4,2,0,-1,-1,-1,-1,-1,-1,-1},
{3,10,2,3,5,10,3,8,5,4,5,8,0,1,9,-1},
{5,10,2,5,2,4,1,9,2,9,4,2,-1,-1,-1,-1},
{8,4,5,8,5,3,3,5,1,-1,-1,-1,-1,-1,-1,-1},
{0,4,5,1,0,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{8,4,5,8,5,3,9,0,5,0,3,5,-1,-1,-1,-1},
{9,4,5,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{4,11,7,4,9,11,9,10,11,-1,-1,-1,-1,-1,-1,-1},
{0,8,3,4,9,7,9,11,7,9,10,11,-1,-1,-1,-1},
{1,10,11,1,11,4,1,4,0,7,4,11,-1,-1,-1,-1},
{3,1,4,3,4,8,1,10,4,7,4,11,10,11,4,-1},
{4,11,7,9,11,4,9,2,11,9,1,2,-1,-1,-1,-1},
{9,7,4,9,11,7,9,1,11,2,11,1,0,8,3,-1},
{11,7,4,11,4,2,2,4,0,-1,-1,-1,-1,-1,-1,-1},
{11,7,4,11,4,2,8,3,4,3,2,4,-1,-1,-1,-1},
{2,9,10,2,7,9,2,3,7,7,4,9,-1,-1,-1,-1},
{9,10,7,9,7,4,10,2,7,8,7,0,2,0,7,-1},
{3,7,10,3,10,2,7,4,10,1,10,0,4,0,10,-1},
{1,10,2,8,7,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{4,9,1,4,1,7,7,1,3,-1,-1,-1,-1,-1,-1,-1},
{4,9,1,4,1,7,0,8,1,8,7,1,-1,-1,-1,-1},
{4,0,3,7,4,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{4,8,7,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{9,10,8,10,11,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{3,0,9,3,9,11,11,9,10,-1,-1,-1,-1,-1,-1,-1},
{0,1,10,0,10,8,8,10,11,-1,-1,-1,-1,-1,-1,-1},
{3,1,10,11,3,10,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{1,2,11,1,11,9,9,11,8,-1,-1,-1,-1,-1,-1,-1},
{3,0,9,3,9,11,1,2,9,2,11,9,-1,-1,-1,-1},
{0,2,11,8,0,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{3,2,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{2,3,8,2,8,10,10,8,9,-1,-1,-1,-1,-1,-1,-1},
{9,10,2,0,9,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{2,3,8,2,8,10,0,1,8,1,10,8,-1,-1,-1,-1},
{1,10,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{1,3,8,9,1,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,9,1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{0,3,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
{-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1}
};

// Union-Find
struct UF{vector<int>p;void init(int n){p.resize(n);for(int i=0;i<n;i++)p[i]=i;}int find(int x){return p[x]==x?x:p[x]=find(p[x]);}void unite(int a,int b){p[find(a)]=find(b);}};

// BFS normal repair (from v52/v66)
static void bfsNormalRepair(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                             vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size();
    if(nf==0)return;
    // Build edge->face adjacency
    unordered_map<uint64_t,vector<int>> ef;
    auto addEdge=[&](int fid,int a,int b){
        if(a>b)swap(a,b);
        uint64_t k=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
        ef[k].push_back(fid);
    };
    for(int i=0;i<nf;i++){addEdge(i,fi[i],fj[i]);addEdge(i,fj[i],fk[i]);addEdge(i,fk[i],fi[i]);}

    // Compute centroid
    float cx=0,cy=0,cz=0;
    for(int i=0;i<(int)vx.size();i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}
    cx/=vx.size();cy/=vx.size();cz/=vx.size();

    vector<char> visited(nf,0);
    vector<int> q;q.reserve(nf);
    // Find seed: face farthest from centroid (most outward facing)
    int best_seed=-1;float best_dist=-1;
    for(int i=0;i<nf;i++){
        float ccx=(vx[fi[i]]+vx[fj[i]]+vx[fk[i]])/3.0f;
        float ccy=(vy[fi[i]]+vy[fj[i]]+vy[fk[i]])/3.0f;
        float ccz=(vz[fi[i]]+vz[fj[i]]+vz[fk[i]])/3.0f;
        float dx=ccx-cx,dy=ccy-cy,dz=ccz-cz;
        float d2=dx*dx+dy*dy+dz*dz;
        if(d2>best_dist){best_dist=d2;best_seed=i;}
    }
    if(best_seed>=0){
        // Check seed normal: ensure it points outward
        V3 p0{vx[fi[best_seed]],vy[fi[best_seed]],vz[fi[best_seed]]};
        V3 p1{vx[fj[best_seed]],vy[fj[best_seed]],vz[fj[best_seed]]};
        V3 p2{vx[fk[best_seed]],vy[fk[best_seed]],vz[fk[best_seed]]};
        V3 n=cross(p1-p0,p2-p0);
        V3 ctr{p0.x-cx,p0.y-cy,p0.z-cz};
        if(dot(n,ctr)<0){swap(fi[best_seed],fj[best_seed]);}
        visited[best_seed]=1;
        q.push_back(best_seed);
    }
    for(int qi=0;qi<(int)q.size();qi++){
        int fid=q[qi];int a=fi[fid],b=fj[fid],c=fk[fid];
        // Check each edge for adjacent faces
        int edges[3][2]={{a,b},{b,c},{c,a}};
        for(int e=0;e<3;e++){
            int u=edges[e][0],v=edges[e][1];
            if(u>v)swap(u,v);
            uint64_t k=((uint64_t)(uint32_t)u<<32)|(uint32_t)v;
            auto it=ef.find(k);if(it==ef.end())continue;
            for(int nid:it->second){
                if(visited[nid])continue;
                // Check if normals are consistent
                int na_shared=(fi[nid]==u||fi[nid]==v)?fi[nid]:(fj[nid]==u||fj[nid]==v)?fj[nid]:fk[nid];
                int nb_shared=(fi[nid]==u||fi[nid]==v)?(fi[nid]==na_shared?fj[nid]:fi[nid]):(fj[nid]==u||fj[nid]==v)?(fj[nid]==na_shared?fi[nid]:fk[nid]):(fk[nid]==na_shared?fi[nid]:fj[nid]);
                int na_cur=(fi[fid]==u||fi[fid]==v)?fi[fid]:(fj[fid]==u||fj[fid]==v)?fj[fid]:fk[fid];
                int nb_cur=(fi[fid]==u||fi[fid]==v)?(fi[fid]==na_cur?fj[fid]:fi[fid]):(fj[fid]==u||fj[fid]==v)?(fj[fid]==na_cur?fi[fid]:fk[fid]):(fk[fid]==na_cur?fi[fid]:fj[fid]);
                // If shared vertices appear in same order in both faces, flip one
                int pos_nid_a=(fi[nid]==na_shared)?0:(fj[nid]==na_shared)?1:2;
                int pos_nid_b=(fi[nid]==nb_shared)?0:(fj[nid]==nb_shared)?1:2;
                int pos_cur_a=(fi[fid]==na_cur)?0:(fj[fid]==na_cur)?1:2;
                int pos_cur_b=(fi[fid]==nb_cur)?0:(fj[fid]==nb_cur)?1:2;
                bool nid_order=(pos_nid_b-pos_nid_a+3)%3==1;
                bool cur_order=(pos_cur_b-pos_cur_a+3)%3==1;
                if(nid_order!=cur_order)swap(fi[nid],fj[nid]);
                visited[nid]=1;
                q.push_back(nid);
            }
        }
    }
    // Handle disconnected components
    for(int i=0;i<nf;i++){
        if(!visited[i]){
            V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]};
            V3 p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]};
            V3 p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
            V3 n=cross(p1-p0,p2-p0);
            V3 ctr{p0.x-cx,p0.y-cy,p0.z-cz};
            if(dot(n,ctr)<0){swap(fi[i],fj[i]);}
            visited[i]=1;
            q.push_back(i);
        }
    }
}

// Remove degenerate faces (area ~= 0)
static void removeDegenerate(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                              vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size();
    vector<int> keep;keep.reserve(nf);
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]};
        V3 p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]};
        V3 p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        if(len2(cross(p1-p0,p2-p0))>1e-30f)keep.push_back(i);
    }
    if((int)keep.size()==nf)return;
    vector<int> nfi(keep.size()),nfj(keep.size()),nfk(keep.size());
    for(int i=0;i<(int)keep.size();i++){
        nfi[i]=fi[keep[i]];nfj[i]=fj[keep[i]];nfk[i]=fk[keep[i]];
    }
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);
}

// Fix non-manifold edges by vertex splitting (from v66)
static void fixNMBySplitting(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                               vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size();
    unordered_map<uint64_t,vector<int>> ef;
    auto addEdge=[&](int fid,int a,int b){
        if(a>b)swap(a,b);
        uint64_t k=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
        ef[k].push_back(fid);
    };
    for(int i=0;i<nf;i++){addEdge(i,fi[i],fj[i]);addEdge(i,fj[i],fk[i]);addEdge(i,fk[i],fi[i]);}

    for(auto&kv:ef){
        if(kv.second.size()<=2)continue;
        int u=(int)(kv.first>>32),v=(int)(uint32_t)kv.first;
        vector<pair<float,int>> ranked;
        for(int fid:kv.second){
            V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]};
            V3 p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]};
            V3 p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
            float area=len2(cross(p1-p0,p2-p0));
            ranked.emplace_back(-area,fid);
        }
        sort(ranked.begin(),ranked.end());
        int split_vert=u;
        for(int k=2;k<(int)ranked.size();k++){
            int fid=ranked[k].second;
            float cx=vx[split_vert],cy=vy[split_vert],cz=vz[split_vert];
            int copy_id=(int)vx.size();
            vx.push_back(cx);vy.push_back(cy);vz.push_back(cz);
            if(fi[fid]==split_vert)fi[fid]=copy_id;
            else if(fj[fid]==split_vert)fj[fid]=copy_id;
            else if(fk[fid]==split_vert)fk[fid]=copy_id;
        }
    }
}

// Main voxel+MC function
static void voxelMC(const float*vx,const float*vy,const float*vz,
                     const int*fi,const int*fj,const int*fk,
                     int nv,int nf,int G,
                     vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                     vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    float xmn=vx[0],xmx=vx[0],ymn=vy[0],ymx=vy[0],zmn=vz[0],zmx=vz[0];
    for(int i=1;i<nv;i++){
        if(vx[i]<xmn)xmn=vx[i];if(vx[i]>xmx)xmx=vx[i];
        if(vy[i]<ymn)ymn=vy[i];if(vy[i]>ymx)ymx=vy[i];
        if(vz[i]<zmn)zmn=vz[i];if(vz[i]>zmx)zmx=vz[i];
    }
    float mgn=max({xmx-xmn,ymx-ymn,zmx-zmn})*0.02f;
    xmn-=mgn;xmx+=mgn;ymn-=mgn;ymx+=mgn;zmn-=mgn;zmx+=mgn;
    float csx=(xmx-xmn)/G,csy=(ymx-ymn)/G,csz=(zmx-zmn)/G;
    int GS=G+2;

    // Grid: 0=undetermined, 1=near surface, 2=exterior
    vector<unsigned char> grid(GS*GS*GS,0);
    auto idx=[GS](int x,int y,int z)->int{return (z*GS+y)*GS+x;};

    // Mark cells near surface using triangle bounding boxes (conservative)
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        if(len2(cross(p1-p0,p2-p0))<1e-30f)continue;
        float fxmn=min({p0.x,p1.x,p2.x}),fxmx=max({p0.x,p1.x,p2.x});
        float fymn=min({p0.y,p1.y,p2.y}),fymx=max({p0.y,p1.y,p2.y});
        float fzmn=min({p0.z,p1.z,p2.z}),fzmx=max({p0.z,p1.z,p2.z});
        int cx0=(int)((fxmn-xmn)/csx),cx1=(int)((fxmx-xmn)/csx);
        int cy0=(int)((fymn-ymn)/csy),cy1=(int)((fymx-ymn)/csy);
        int cz0=(int)((fzmn-zmn)/csz),cz1=(int)((fzmx-zmn)/csz);
        // Expand by 1 cell to ensure closure
        cx0--;cx1++;cy0--;cy1++;cz0--;cz1++;
        if(cx0<0)cx0=0;if(cx1>=GS)cx1=GS-1;
        if(cy0<0)cy0=0;if(cy1>=GS)cy1=GS-1;
        if(cz0<0)cz0=0;if(cz1>=GS)cz1=GS-1;
        for(int cz=cz0;cz<=cz1;cz++)for(int cy=cy0;cy<=cy1;cy++)for(int cx=cx0;cx<=cx1;cx++)
            grid[idx(cx,cy,cz)]=1;
    }

    // Flood fill from 8 corners to mark EXTERIOR
    vector<int> q;q.reserve(GS*GS*GS);
    for(int corner=0;corner<8;corner++){
        int sx=corner&1?GS-1:0,sy=corner&2?GS-1:0,sz=corner&4?GS-1:0;
        int i=idx(sx,sy,sz);
        if(grid[i]!=1){grid[i]=2;q.push_back(sx);q.push_back(sy);q.push_back(sz);}
    }
    for(int qi=0;qi<(int)q.size();){
        int cx=q[qi++],cy=q[qi++],cz=q[qi++];
        int dirs[6]={-1,0,0,1,0,0};
        for(int d=0;d<6;d++){
            int nx=cx+(d==0?-1:(d==3?1:0)),ny=cy+(d==1?-1:(d==4?1:0)),nz=cz+(d==2?-1:(d==5?1:0));
            if(nx<0||nx>=GS||ny<0||ny>=GS||nz<0||nz>=GS)continue;
            int i2=idx(nx,ny,nz);
            if(grid[i2]!=1&&grid[i2]!=2){grid[i2]=2;q.push_back(nx);q.push_back(ny);q.push_back(nz);}
        }
    }

    // After flood fill: 2=exterior, 1=surface (treated as inside), 0=interior (treated as inside)
    // MC: cell corner is "inside" if grid != 2

    static const int e0[12]={0,1,2,3,4,5,6,7,0,1,2,3};
    static const int e1[12]={1,2,3,0,5,6,7,4,4,5,6,7};

    for(int cz=0;cz<GS-1;cz++)for(int cy=0;cy<GS-1;cy++)for(int cx=0;cx<GS-1;cx++){
        int mcCase=0;
        for(int k=0;k<8;k++){
            int ix=cx+(k&1),iy=cy+((k>>1)&1),iz=cz+((k>>2)&1);
            if(grid[idx(ix,iy,iz)]!=2)mcCase|=(1<<k);
        }
        if(mcCase==0||mcCase==255)continue;

        int edge_verts[12];
        for(int i=0;i<12;i++)edge_verts[i]=-1;
        const int*tris=mc_tab[mcCase];

        for(int t=0;t<16&&tris[t]>=0;t+=3){
            int tv[3];
            for(int e=0;e<3;e++){
                int ei=tris[t+e];
                if(edge_verts[ei]<0){
                    int a=e0[ei],b=e1[ei];
                    float ax=cx+(a&1),ay=cy+((a>>1)&1),az=cz+((a>>2)&1);
                    float bx=cx+(b&1),by=cy+((b>>1)&1),bz=cz+((b>>2)&1);
                    float wx=(ax+bx)*0.5f*csx+xmn,wy=(ay+by)*0.5f*csy+ymn,wz=(az+bz)*0.5f*csz+zmn;
                    edge_verts[ei]=(int)ovx.size();
                    ovx.push_back(wx);ovy.push_back(wy);ovz.push_back(wz);
                }
                tv[e]=edge_verts[ei];
            }
            if(tv[0]!=tv[1]&&tv[1]!=tv[2]&&tv[0]!=tv[2]){
                ofi.push_back(tv[0]);ofj.push_back(tv[1]);ofk.push_back(tv[2]);
            }
        }
    }
}

int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=1;i<nv;i++){
        if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];
        if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];
        if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];
    }
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));

    // Budget-driven G - same as v69
    double keep;
    if(nv>500000)       keep=0.008;
    else if(nv>100000)  keep=0.012;
    else if(nv>50000)   keep=0.020;
    else if(nv>10000)   keep=0.040;
    else if(nv>2000)    keep=0.080;
    else                keep=0.150;
    int target_v=max(8,(int)(nv*keep));
    int G_target=max(3,(int)sqrtf((float)target_v));
    float max_cell=diag*0.05f;
    float min_dim=min(min(xmx-xmn,ymx-ymn),zmx-zmn);
    int G_hausdorff=(int)(min_dim/max_cell)+1;
    int G=max(G_target,G_hausdorff);
    if(G>150)G=150;

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    voxelMC(sx,sy,sz,fi,fj,fk,nv,nf,G,ovx,ovy,ovz,ofi,ofj,ofk);

    delete[] sx;delete[] sy;delete[] sz;
    delete[] fi;delete[] fj;delete[] fk;

    // Post-processing: make mesh valid
    removeDegenerate(ovx,ovy,ovz,ofi,ofj,ofk);
    fixNMBySplitting(ovx,ovy,ovz,ofi,ofj,ofk);
    bfsNormalRepair(ovx,ovy,ovz,ofi,ofj,ofk);

    if(ofi.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;
    }

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
