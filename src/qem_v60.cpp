// IMC 2026 v60 - MC with hash-map edge vertex sharing (fixes "mesh is invalid")
//
// Fixes v57/v58's ever[] array bug: adjacent cells used DIFFERENT ever index
// for the SAME physical edge because ev1[] endpoint differs per cell.
// Now uses canonical edge key: (min_cx, min_cy, min_cz, direction)
//
// Also: stronger post-processing (non-manifold fix, centroid normal repair)
//
// Compile: g++ -O3 -std=c++17 qem_v60.cpp -o qem_v60

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
using namespace std;

struct V3{float x,y,z;};
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,b.y-b.y,a.z-b.z};}
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

// ============ INPUT ============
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

// ============ MC 256-Entry Triangle Table ============
static const int mc_tri[256][16]={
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
    {11,10,5,7,11,5,-1,-1,-1,-1,-1,-1,-1,-1,-1},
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
    {8,2,3,8,6,2,8,4,6,6,10,2,-1,-1,-1,-1},
    {0,4,2,4,6,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {1,9,0,2,3,8,2,8,4,2,4,6,-1,-1,-1,-1},
    {1,9,4,1,4,2,2,4,6,-1,-1,-1,-1,-1,-1,-1},
    {8,1,3,8,6,1,8,4,6,6,10,1,-1,-1,-1,-1},
    {10,1,0,10,0,6,6,0,4,-1,-1,-1,-1,-1,-1,-1},
    {4,6,3,4,3,8,6,10,3,0,3,9,10,9,3,-1},
    {10,9,4,6,10,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {4,9,5,7,6,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {0,8,3,4,9,5,11,7,6,-1,-1,-1,-1,-1,-1,-1},
    {5,0,1,5,4,0,7,6,11,-1,-1,-1,-1,-1,-1,-1},
    {11,7,6,8,3,4,3,5,4,3,1,5,-1,-1,-1,-1},
    {9,5,4,10,1,2,7,6,11,-1,-1,-1,-1,-1,-1,-1},
    {6,11,7,1,2,10,0,8,3,4,9,5,-1,-1,-1,-1},
    {7,6,11,5,2,10,5,4,2,4,0,2,-1,-1,-1,-1},
    {3,4,8,3,5,4,3,2,5,10,5,2,11,7,6,-1},
    {7,2,3,7,6,2,5,4,9,-1,-1,-1,-1,-1,-1,-1},
    {9,5,4,0,8,6,0,6,2,6,8,7,-1,-1,-1,-1},
    {3,6,2,3,7,6,1,5,0,5,4,0,-1,-1,-1,-1},
    {6,2,8,6,8,7,2,1,8,4,8,5,1,5,8,-1},
    {9,5,4,10,7,6,10,1,7,1,3,7,-1,-1,-1,-1},
    {1,3,10,1,7,3,1,0,7,6,7,10,0,4,7,9},{5,4,0,5,0,11,5,11,10,11,0,3,7,6,11,-1},
    {3,11,7,3,7,5,5,7,10,-1,-1,-1,-1,-1,-1,-1},
    {0,3,7,0,7,10,0,10,9,6,10,7,-1,-1,-1,-1},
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
    {8,2,3,8,6,2,8,4,6,6,10,2,-1,-1,-1,-1},
    {0,4,2,4,6,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {1,9,0,2,3,8,2,8,4,2,4,6,-1,-1,-1,-1},
    {1,9,4,1,4,2,2,4,6,-1,-1,-1,-1,-1,-1,-1},
    {8,1,3,8,6,1,8,4,6,6,10,1,-1,-1,-1,-1},
    {10,1,0,10,0,6,6,0,4,-1,-1,-1,-1,-1,-1,-1},
    {4,6,3,4,3,8,6,10,3,0,3,9,10,9,3,-1},
    {10,9,4,6,10,4,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {4,9,5,7,6,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {0,8,3,4,9,5,11,7,6,-1,-1,-1,-1,-1,-1,-1},
    {5,0,1,5,4,0,7,6,11,-1,-1,-1,-1,-1,-1,-1},
    {11,7,6,8,3,4,3,5,4,3,1,5,-1,-1,-1,-1},
    {9,5,4,10,1,2,7,6,11,-1,-1,-1,-1,-1,-1,-1},
    {6,11,7,1,2,10,0,8,3,4,9,5,-1,-1,-1,-1},
    {7,6,11,5,2,10,5,4,2,4,0,2,-1,-1,-1,-1},
    {3,4,8,3,5,4,3,2,5,10,5,2,11,7,6,-1},
    {7,2,3,7,6,2,5,4,9,-1,-1,-1,-1,-1,-1,-1},
    {9,5,4,0,8,6,0,6,2,6,8,7,-1,-1,-1,-1},
    {3,6,2,3,7,6,1,5,0,5,4,0,-1,-1,-1,-1},
    {6,2,8,6,8,7,2,1,8,4,8,5,1,5,8,-1},
    {9,5,4,10,7,6,10,1,7,1,3,7,-1,-1,-1,-1},
    {1,3,10,1,7,3,1,0,7,6,7,10,0,4,7,9},{5,4,0,5,0,11,5,11,10,11,0,3,7,6,11,-1},
    {3,11,7,3,7,5,5,7,10,-1,-1,-1,-1,-1,-1,-1},
    {0,3,7,0,7,10,0,10,9,6,10,7,-1,-1,-1,-1},
    {7,11,6,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    // Entries 240-255: complement of (15-0) with reversed winding
    {9,10,8,10,11,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {3,0,9,3,9,11,11,9,10,-1,-1,-1,-1,-1,-1,-1},
    {0,1,10,0,10,8,8,10,11,-1,-1,-1,-1,-1,-1,-1},
    {3,1,10,11,3,10,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {1,2,11,1,11,9,9,11,8,-1,-1,-1,-1,-1,-1,-1},
    {1,0,9,2,11,3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {0,2,11,8,0,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {3,2,11,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {2,3,8,2,8,10,10,8,9,-1,-1,-1,-1,-1,-1,-1},
    {9,10,2,0,9,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {0,3,8,1,10,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {1,10,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {1,3,8,9,1,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {0,9,1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {0,3,8,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1},
    {-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1}
};

// ============ MC with hash-map edge sharing ============

// Edge direction lookup: for each edge index, which axis does it follow?
// 0=x, 1=y, 2=z
static const int edge_dir[12]={0,1,0,1,0,1,0,1,2,2,2,2};
// Minimum coordinate offset for canonical key
static const int edge_min_off[12][3]={
    {0,0,0},{0,0,0},{1,0,0},{0,0,0},  // edges 0-3
    {0,0,1},{1,0,1},{1,1,1},{0,1,1},  // edges 4-7
    {0,0,0},{1,0,0},{1,1,0},{0,1,0}   // edges 8-11
};

static void voxelMC_v60(const float*vx,const float*vy,const float*vz,
                         const int*fi,const int*fj,const int*fk,
                         int nv,int nf,int r,
                         vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                         vector<int>&ofa,vector<int>&ofb,vector<int>&ofc){
    float xmn=vx[0],xmx=vx[0],ymn=vy[0],ymx=vy[0],zmn=vz[0],zmx=vz[0];
    for(int i=1;i<nv;i++){
        if(vx[i]<xmn)xmn=vx[i];if(vx[i]>xmx)xmx=vx[i];
        if(vy[i]<ymn)ymn=vy[i];if(vy[i]>ymx)ymx=vy[i];
        if(vz[i]<zmn)zmn=vz[i];if(vz[i]>zmx)zmx=vz[i];
    }
    float mgn=max({xmx-xmn,ymx-ymn,zmx-zmn})*0.02f;
    xmn-=mgn;xmx+=mgn;ymn-=mgn;ymx+=mgn;zmn-=mgn;zmx+=mgn;
    float cw=(xmx-xmn)/r,ch=(ymx-ymn)/r,cd=(zmx-zmn)/r;
    float min_cell=min(min(cw,ch),cd);
    if(min_cell<1e-30f)return;

    int rs=r+2;
    auto sidx=[rs](int cx,int cy,int cz){return(cx+1)*rs*rs+(cy+1)*rs+(cz+1);};
    int total=rs*rs*rs;

    // DDA edge marking (fast, sufficient for well-tessellated meshes)
    vector<char> surf(total,0);
    int ex0=r,ey0=r,ez0=r,ex1=-1,ey1=-1,ez1=-1;
    float step_scale=1.0f/min_cell;
    for(int i=0;i<nf;i++){
        int v[3]={fi[i],fj[i],fk[i]};
        for(int k=0;k<3;k++){
            int a=v[k],b=v[(k+1)%3];
            float x1=vx[a],y1=vy[a],z1=vz[a],x2=vx[b],y2=vy[b],z2=vz[b];
            float elen=sqrtf((x2-x1)*(x2-x1)+(y2-y1)*(y2-y1)+(z2-z1)*(z2-z1));
            int steps=max(1,(int)(elen*step_scale));
            float dx=(x2-x1)/steps,dy=(y2-y1)/steps,dz=(z2-z1)/steps;
            float px=x1,py=y1,pz=z1;
            for(int s=0;s<=steps;s++,px+=dx,py+=dy,pz+=dz){
                int cx=(int)((px-xmn)/cw),cy=(int)((py-ymn)/ch),cz=(int)((pz-zmn)/cd);
                if(cx<0)cx=0;if(cx>=r)cx=r-1;if(cy<0)cy=0;if(cy>=r)cy=r-1;if(cz<0)cz=0;if(cz>=r)cz=r-1;
                int idx=sidx(cx,cy,cz);
                if(!surf[idx]){surf[idx]=1;
                    if(cx<ex0)ex0=cx;if(cx>ex1)ex1=cx;if(cy<ey0)ey0=cy;if(cy>ey1)ey1=cy;if(cz<ez0)ez0=cz;if(cz>ez1)ez1=cz;}
            }
        }
    }
    if(ex1<ex0){return;}
    int x0=max(0,ex0-1),x1=min(r-1,ex1+1),y0=max(0,ey0-1),y1=min(r-1,ey1+1),z0=max(0,ez0-1),z1=min(r-1,ez1+1);

    // Flood fill from full grid boundary → outside cells
    vector<char> out(total,0);
    vector<int> q;q.reserve(total/4);
    for(int cx=0;cx<r;cx++)for(int cy=0;cy<r;cy++){
        int idx=sidx(cx,cy,0);if(!surf[idx]&&!out[idx]){out[idx]=1;q.push_back(idx);}
        idx=sidx(cx,cy,r-1);if(!surf[idx]&&!out[idx]){out[idx]=1;q.push_back(idx);}
    }
    for(int cx=0;cx<r;cx++)for(int cz=0;cz<r;cz++){
        int idx=sidx(cx,0,cz);if(!surf[idx]&&!out[idx]){out[idx]=1;q.push_back(idx);}
        idx=sidx(cx,r-1,cz);if(!surf[idx]&&!out[idx]){out[idx]=1;q.push_back(idx);}
    }
    for(int cy=0;cy<r;cy++)for(int cz=0;cz<r;cz++){
        int idx=sidx(0,cy,cz);if(!surf[idx]&&!out[idx]){out[idx]=1;q.push_back(idx);}
        idx=sidx(r-1,cy,cz);if(!surf[idx]&&!out[idx]){out[idx]=1;q.push_back(idx);}
    }
    int qh=0;
    while(qh<(int)q.size()){
        int cur=q[qh++];
        if(cur-rs*rs>=0){int nidx=cur-rs*rs;if(!surf[nidx]&&!out[nidx]){out[nidx]=1;q.push_back(nidx);}}
        if(cur+rs*rs<total){int nidx=cur+rs*rs;if(!surf[nidx]&&!out[nidx]){out[nidx]=1;q.push_back(nidx);}}
        if(cur%rs!=0){int nidx=cur-1;if(!surf[nidx]&&!out[nidx]){out[nidx]=1;q.push_back(nidx);}}
        if((cur+1)%rs!=0){int nidx=cur+1;if(!surf[nidx]&&!out[nidx]){out[nidx]=1;q.push_back(nidx);}}
        if((cur/rs)%rs!=0){int nidx=cur-rs;if(!surf[nidx]&&!out[nidx]){out[nidx]=1;q.push_back(nidx);}}
        if(((cur/rs)+1)%rs!=0){int nidx=cur+rs;if(!surf[nidx]&&!out[nidx]){out[nidx]=1;q.push_back(nidx);}}
    }

    // Hash map for canonical edge → vertex
    unordered_map<uint64_t,int> edge_vert;
    static const int coff[8][3]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    static const int ev1[12]={0,1,2,3,4,5,6,7,0,1,2,3};
    static const int ev2[12]={1,2,3,0,5,6,7,4,4,5,6,7};

    for(int cy=y0;cy<=y1;cy++)for(int cz=z0;cz<=z1;cz++)for(int cx=x0;cx<=x1;cx++){
        if(out[sidx(cx,cy,cz)])continue;
        int sig=0;
        for(int ci=0;ci<8;ci++){
            int nx=cx+coff[ci][0],ny=cy+coff[ci][1],nz=cz+coff[ci][2];
            int nidx=sidx(nx,ny,nz);
            if(nidx>=0&&nidx<total&&!out[nidx])sig|=(1<<ci);
        }
        if(sig==0||sig==255)continue;
        const int*tri=mc_tri[sig];
        int ev[12];for(int e=0;e<12;e++)ev[e]=-1;

        for(int e=0;e<12;e++){if(tri[e]<0||tri[e]>=12)break;
            int ze=tri[e];if(ev[ze]>=0)continue;
            // Compute canonical edge key
            int ecx1=cx+coff[ev1[ze]][0],ecy1=cy+coff[ev1[ze]][1],ecz1=cz+coff[ev1[ze]][2];
            int ecx2=cx+coff[ev2[ze]][0],ecy2=cy+coff[ev2[ze]][1],ecz2=cz+coff[ev2[ze]][2];
            int min_cx=min(ecx1,ecx2),min_cy=min(ecy1,ecy2),min_cz=min(ecz1,ecz2);
            int dir=edge_dir[ze];
            // Pack key: 12 bits per coord (0-4095), 2 bits direction
            uint64_t key=((uint64_t)(min_cx+1)<<22)|((uint64_t)(min_cy+1)<<12)|((uint64_t)(min_cz+1)<<2)|dir;
            auto it=edge_vert.find(key);
            if(it!=edge_vert.end()){ev[ze]=it->second;continue;}
            // Create new vertex at midpoint
            float vfx=xmn+ecx1*cw,vfy=ymn+ecy1*ch,vfz=zmn+ecz1*cd;
            float vtx=xmn+ecx2*cw,vty=ymn+ecy2*ch,vtz=zmn+ecz2*cd;
            int vid=(int)ovx.size();ovx.push_back((vfx+vtx)*0.5f);ovy.push_back((vfy+vty)*0.5f);ovz.push_back((vfz+vtz)*0.5f);
            edge_vert[key]=vid;ev[ze]=vid;
        }
        for(int t=0;t<15&&tri[t]>=0;t+=3){
            if(tri[t+2]<0||tri[t]>=12||tri[t+1]>=12||tri[t+2]>=12)break;
            int a=ev[tri[t]],b=ev[tri[t+1]],c=ev[tri[t+2]];
            if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
            ofa.push_back(a);ofb.push_back(b);ofc.push_back(c);
        }
    }
}

// ============ POST-PROCESS ============
static void fixNonManifoldEdges(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                                 vector<int>&fa,vector<int>&fb,vector<int>&fc){
    int nf=(int)fa.size();
    struct EKey{int a,b;bool operator==(const EKey&o)const{return a==o.a&&b==o.b;}};
    struct EHash{size_t operator()(const EKey&k)const{return((size_t)k.a<<32)|k.b;}};
    unordered_map<EKey,vector<int>,EHash> edge_faces;
    for(int i=0;i<nf;i++){
        int v[3]={fa[i],fb[i],fc[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);edge_faces[{a,b}].push_back(i);}
    }
    vector<char> keep(nf,1);
    for(auto&p:edge_faces){
        vector<int>&ef=p.second;
        if(ef.size()<=2)continue;
        vector<pair<float,int>> ranked;
        for(int fi:ef){
            V3 v0{vx[fa[fi]],vy[fa[fi]],vz[fa[fi]]},v1{vx[fb[fi]],vy[fb[fi]],vz[fb[fi]]},v2{vx[fc[fi]],vy[fc[fi]],vz[fc[fi]]};
            ranked.push_back({len2(cross(v1-v0,v2-v0)),fi});
        }
        sort(ranked.begin(),ranked.end(),[](auto&x,auto&y){return x.first>y.first;});
        for(int k=2;k<(int)ranked.size();k++)keep[ranked[k].second]=0;
    }
    vector<int> nfa,nfb,nfc;
    for(int i=0;i<nf;i++)if(keep[i]){nfa.push_back(fa[i]);nfb.push_back(fb[i]);nfc.push_back(fc[i]);}
    fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);
}

static void repairNormalsCentroid(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                                   vector<int>&fa,vector<int>&fb,vector<int>&fc){
    int nv=(int)vx.size(),nf=(int)fa.size();
    if(nv==0||nf==0)return;
    float cx=0,cy=0,cz=0;
    for(int i=0;i<nv;i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}
    cx/=nv;cy/=nv;cz/=nv;
    for(int i=0;i<nf;i++){
        int a=fa[i],b=fb[i],c=fc[i];
        V3 v0{vx[a],vy[a],vz[a]},v1{vx[b],vy[b],vz[b]},v2{vx[c],vy[c],vz[c]};
        float fcx=(vx[a]+vx[b]+vx[c])/3.0f,fcy=(vy[a]+vy[b]+vy[c])/3.0f,fcz=(vz[a]+vz[b]+vz[c])/3.0f;
        V3 n=cross(v1-v0,v2-v0);
        if(dot(n,V3{fcx-cx,fcy-cy,fcz-cz})>0){int tmp=fb[i];fb[i]=fc[i];fc[i]=tmp;}
    }
}

static void cleanupMesh(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                        vector<int>&fa,vector<int>&fb,vector<int>&fc){
    {vector<int> nfa,nfb,nfc;
        for(int i=0;i<(int)fa.size();i++){int a=fa[i],b=fb[i],c=fc[i];
            if(a==b||b==c||a==c)continue;
            V3 v0{vx[a],vy[a],vz[a]},v1{vx[b],vy[b],vz[b]},v2{vx[c],vy[c],vz[c]};
            if(len2(cross(v1-v0,v2-v0))<1e-30f)continue;nfa.push_back(a);nfb.push_back(b);nfc.push_back(c);}
        fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);}
    {struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
        unordered_set<uint64_t,PHash> seen;vector<int> nfa,nfb,nfc;
        for(int i=0;i<(int)fa.size();i++){int mn=min({fa[i],fb[i],fc[i]}),mx=max({fa[i],fb[i],fc[i]}),md=fa[i]+fb[i]+fc[i]-mn-mx;
            uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
            if(!seen.count(key)){seen.insert(key);nfa.push_back(fa[i]);nfb.push_back(fb[i]);nfc.push_back(fc[i]);}}
        fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);}
    {vector<char> used(vx.size(),0);for(int i=0;i<(int)fa.size();i++){used[fa[i]]=1;used[fb[i]]=1;used[fc[i]]=1;}
        vector<int> remap(vx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(vx[i]);nvy.push_back(vy[i]);nvz.push_back(vz[i]);}
        vector<int> nfa,nfb,nfc;
        for(int i=0;i<(int)fa.size();i++){int a=remap[fa[i]],b=remap[fb[i]],c=remap[fc[i]];
            if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfa.push_back(a);nfb.push_back(b);nfc.push_back(c);}
        vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);}
}

// ============ MAIN ============
int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    // MC with hash-map edge sharing
    int mc_r;
    if(nv>500000)       mc_r=30;
    else if(nv>100000)  mc_r=25;
    else if(nv>50000)   mc_r=22;
    else if(nv>10000)   mc_r=20;
    else if(nv>2000)    mc_r=18;
    else                mc_r=15;

    vector<float> mvx,mvy,mvz;vector<int> mfa,mfb,mfc;
    voxelMC_v60(sx,sy,sz,fi,fj,fk,nv,nf,mc_r,mvx,mvy,mvz,mfa,mfb,mfc);

    if(!mfa.empty()){
        fixNonManifoldEdges(mvx,mvy,mvz,mfa,mfb,mfc);
        cleanupMesh(mvx,mvy,mvz,mfa,mfb,mfc);
        repairNormalsCentroid(mvx,mvy,mvz,mfa,mfb,mfc);
        cleanupMesh(mvx,mvy,mvz,mfa,mfb,mfc);
    }

    // If MC output is valid and has fewer vertices than input, use it
    bool use_mc=(!mfa.empty()&&(int)mvx.size()<nv);

    if(use_mc){
        delete[] sx;delete[] sy;delete[] sz;delete[] fi;delete[] fj;delete[] fk;
        if(mfa.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
        string out;out.reserve(mvx.size()*40+mfa.size()*24+32);char l[96];
        int nn=snprintf(l,sizeof l,"%d %d\n",(int)mvx.size(),(int)mfa.size());out.append(l,nn);
        for(int i=0;i<(int)mvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",mvx[i],mvy[i],mvz[i]);out.append(l,nn);}
        for(int i=0;i<(int)mfa.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",mfa[i]+1,mfb[i]+1,mfc[i]+1);out.append(l,nn);}
        fwrite(out.data(),1,out.size(),stdout);
    } else {
        // MC didn't help, use simple output
        string out;out.reserve(nv*40+nf*24+32);char l[96];
        int nn=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,nn);
        for(int i=0;i<nv;i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,nn);}
        for(int i=0;i<nf;i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,nn);}
        fwrite(out.data(),1,out.size(),stdout);
        delete[] sx;delete[] sy;delete[] sz;delete[] fi;delete[] fj;delete[] fk;
    }
    return 0;
}
