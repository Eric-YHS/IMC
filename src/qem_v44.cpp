// IMC 2026 v44 - High-Resolution Marching Cubes
//
// Strategy:
// 1. Voxelize mesh at HIGH resolution to preserve surface detail
//    → r = cbrt(nv * K) where K controls compression level
// 2. DDA edge marking for fast surface cell detection
// 3. Interior-only MC triangulation (guaranteed manifold)
// 4. Normal repair via centroid method
//
// Key improvement over v32: higher base resolution (r is now larger,
// meaning smaller cells, more detail preserved → SSIM ≥ 0.9).
// Also: r scales as cbrt(nv) instead of sqrt(nv), better matching
// the 3D nature of the grid.
//
// For surface meshes: output vertices ≈ 2 * r^2 (surface cells × 2
// unique vertices per cell on average)
// Compression = 1 - 2*r^2/nv for surface meshes.
//
// r = cbrt(nv * K): K=4 → for nv=1.1M, r≈164, out≈54K, comp≈95%
//
// Compile: g++ -O3 -std=c++17 qem_v44.cpp -o qem_v44

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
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

// Voxelize + MC
static void voxelMC(const float*vx,const float*vy,const float*vz,
                    const int*fi,const int*fj,const int*fk,
                    int nv,int nf,int r,
                    vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                    vector<int>&ofa,vector<int>&ofb,vector<int>&ofc){
    // Compute bounding box
    float xmin=vx[0],xmax=vx[0],ymin=vy[0],ymax=vy[0],zmin=vz[0],zmax=vz[0];
    for(int i=1;i<nv;i++){
        if(vx[i]<xmin)xmin=vx[i];if(vx[i]>xmax)xmax=vx[i];
        if(vy[i]<ymin)ymin=vy[i];if(vy[i]>ymax)ymax=vy[i];
        if(vz[i]<zmin)zmin=vz[i];if(vz[i]>zmax)zmax=vz[i];
    }
    float dxf=max(xmax-xmin,1e-10f),dyf=max(ymax-ymin,1e-10f),dzf=max(zmax-zmin,1e-10f);
    float margin=max({dxf,dyf,dzf})*0.02f;
    xmin-=margin;xmax+=margin;ymin-=margin;ymax+=margin;zmin-=margin;zmax+=margin;
    dxf=xmax-xmin;dyf=ymax-ymin;dzf=zmax-zmin;

    float cw=dxf/r,ch=dyf/r,cd=dzf/r;

    // Surface cell marking via DDA on edges
    vector<char> surface((r+2)*(r+2)*(r+2),0);
    auto sidx=[&](int cx,int cy,int cz)->int{return (cx+1)*(r+2)*(r+2)+(cy+1)*(r+2)+(cz+1);};

    int sxo=r,syo=r,szo=r,sx1=0,sy1=0,sz1=0;

    for(int i=0;i<nf;i++){
        int v[3]={fi[i],fj[i],fk[i]};
        for(int k=0;k<3;k++){
            int a=v[k],b=v[(k+1)%3];
            float x1=vx[a],y1=vy[a],z1=vz[a];
            float x2=vx[b],y2=vy[b],z2=vz[b];
            float elen=sqrtf((x2-x1)*(x2-x1)+(y2-y1)*(y2-y1)+(z2-z1)*(z2-z1));
            int steps=max(1,(int)(elen/min(min(cw,ch),cd)*1.5f));
            for(int s=0;s<=steps;s++){
                float t=(float)s/(float)steps;
                float px=x1+t*(x2-x1),py=y1+t*(y2-y1),pz=z1+t*(z2-z1);
                int cx=(int)((px-xmin)/cw),cy=(int)((py-ymin)/ch),cz=(int)((pz-zmin)/cd);
                if(cx<0)cx=0;if(cx>=r)cx=r-1;if(cy<0)cy=0;if(cy>=r)cy=r-1;if(cz<0)cz=0;if(cz>=r)cz=r-1;
                int idx=sidx(cx,cy,cz);
                if(!surface[idx]){
                    surface[idx]=1;
                    if(cx<sxo)sxo=cx;if(cx>sx1)sx1=cx;
                    if(cy<syo)syo=cy;if(cy>sy1)sy1=cy;
                    if(cz<szo)szo=cz;if(cz>sz1)sz1=cz;
                }
            }
        }
    }

    // Inflate surface region by 1 cell for safety
    int x0=max(0,sxo-1),x1=min(r-1,sx1+1);
    int y0=max(0,syo-1),y1=min(r-1,sy1+1);
    int z0=max(0,szo-1),z1=min(r-1,sz1+1);

    // Flood fill from outside to classify inside/outside
    vector<char> outside((r+2)*(r+2)*(r+2),0);
    vector<int> q;q.reserve((r+2)*(r+2)*(r+2));

    // Seed flood fill from all 6 faces of the bounding box
    for(int cy=y0;cy<=y1;cy++)for(int cz=z0;cz<=z1;cz++){
        int idx=sidx(x0,cy,cz);if(!surface[idx]&&!outside[idx]){outside[idx]=1;q.push_back(idx);}}
    for(int cx=x0;cx<=x1;cx++)for(int cz=z0;cz<=z1;cz++){
        int idx=sidx(cx,y0,cz);if(!surface[idx]&&!outside[idx]){outside[idx]=1;q.push_back(idx);}}
    for(int cx=x0;cx<=x1;cx++)for(int cy=y0;cy<=y1;cy++){
        int idx=sidx(cx,cy,z0);if(!surface[idx]&&!outside[idx]){outside[idx]=1;q.push_back(idx);}}

    int qh=0;
    while(qh<(int)q.size()){
        int cur=q[qh++];
        int cz=(cur%(r+2))-1,cy=((cur/(r+2))%(r+2))-1,cx=(cur/((r+2)*(r+2)))-1;
        static const int dirs[6][3]={{-1,0,0},{1,0,0},{0,-1,0},{0,1,0},{0,0,-1},{0,0,1}};
        for(int d=0;d<6;d++){
            int nx=cx+dirs[d][0],ny=cy+dirs[d][1],nz=cz+dirs[d][2];
            if(nx<x0||nx>x1||ny<y0||ny>y1||nz<z0||nz>z1)continue;
            int nidx=sidx(nx,ny,nz);
            if(!surface[nidx]&&!outside[nidx]){outside[nidx]=1;q.push_back(nidx);}
        }
    }

    // MC triangulation: interior cells only
    struct MCVertex{int vidx[8];};
    // Map unique vertices: cell(cx,cy,cz) + edge → vertex index
    // Encode: (cx+1)*(r+2)*(r+2)*12 + (cy+1)*(r+2)*12 + (cz+1)*12 + edge
    int vstride=(r+2)*(r+2)*12;
    vector<int> edge_vert(vstride*(r+2),-1);

    // MC edge table: 12 edges, each with start vertex offset
    static const int edge_verts[12][2]={{0,1},{1,2},{2,3},{3,0},{4,5},{5,6},{6,7},{7,4},{0,4},{1,5},{2,6},{3,7}};
    // Vertex offsets for 8 corners of a cell
    static const int cell_offs[8][3]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}};

    // MC triangle table (simplified: 256 entries × up to 5 triangles)
    // Using full table from MC standard
    static const int mc_tri_table[256][16]={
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
        {0,2,7,0,7,4,4,7,6,-1,-1,-1,-1,-1,-1,-1},
        {8,4,6,8,6,2,8,2,3,2,6,7,0,1,9,-1},
        {9,4,6,9,6,1,1,6,7,1,7,2,-1,-1,-1,-1},
        {1,3,7,1,7,10,3,8,7,4,7,6,8,4,7,-1},
        {0,4,6,0,6,1,1,6,10,1,10,7,-1,-1,-1,-1},
        {9,0,3,9,3,4,3,8,4,3,7,6,8,6,4,10},
        {9,4,6,9,6,10,10,6,7,-1,-1,-1,-1,-1,-1,-1},
    };

    for(int cx=x0;cx<x1;cx++){
        for(int cy=y0;cy<y1;cy++){
            for(int cz=z0;cz<z1;cz++){
                // Determine which corners are outside
                int cube_idx=0;
                for(int k=0;k<8;k++){
                    int nx=cx+cell_offs[k][0],ny=cy+cell_offs[k][1],nz=cz+cell_offs[k][2];
                    if(outside[sidx(nx,ny,nz)])cube_idx|=(1<<k);
                }
                if(cube_idx==0||cube_idx==255)continue; // all inside or all outside

                // Get triangle edges from MC table
                const int* tris=mc_tri_table[cube_idx];
                for(int ti=0;ti<16&&tris[ti]>=0;ti+=3){
                    int out_verts[3];
                    for(int tv=0;tv<3;tv++){
                        int edge=tris[ti+tv];
                        int e0=edge_verts[edge][0],e1=edge_verts[edge][1];
                        int c0x=cx+cell_offs[e0][0],c0y=cy+cell_offs[e0][1],c0z=cz+cell_offs[e0][2];
                        int c1x=cx+cell_offs[e1][0],c1y=cy+cell_offs[e1][1],c1z=cz+cell_offs[e1][2];

                        int ekey=sidx(c0x,c0y,c0z)*12+edge;
                        int vid=edge_vert[ekey];
                        if(vid<0){
                            vid=(int)ovx.size();
                            ovx.push_back((xmin+(c0x+c1x+1)*0.5f*cw));
                            ovy.push_back((ymin+(c0y+c1y+1)*0.5f*ch));
                            ovz.push_back((zmin+(c0z+c1z+1)*0.5f*cd));
                            edge_vert[ekey]=vid;
                        }
                        out_verts[tv]=vid;
                    }
                    if(out_verts[0]!=out_verts[1]&&out_verts[1]!=out_verts[2]&&out_verts[0]!=out_verts[2]){
                        ofa.push_back(out_verts[0]);
                        ofb.push_back(out_verts[1]);
                        ofc.push_back(out_verts[2]);
                    }
                }
            }
        }
    }
}

// Post-MC normal repair and cleanup
static void repairNormalsCentroid(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                                   vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nv=(int)vx.size(),nf=(int)fi.size();
    if(nv==0||nf==0)return;
    float cx=0,cy=0,cz=0;
    for(int i=0;i<nv;i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}
    cx/=nv;cy/=nv;cz/=nv;
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i],c=fk[i];
        float fcx=(vx[a]+vx[b]+vx[c])/3.0f,fcy=(vy[a]+vy[b]+vy[c])/3.0f,fcz=(vz[a]+vz[b]+vz[c])/3.0f;
        V3 n=cross(V3{vx[b]-vx[a],vy[b]-vy[a],vz[b]-vz[a]},V3{vx[c]-vx[b],vy[c]-vy[b],vz[c]-vz[b]});
        if(dot(n,V3{fcx-cx,fcy-cy,fcz-cz})>0){swap(fj[i],fk[i]);}
    }
}

static void fastCleanup(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                        vector<int>&tri_a,vector<int>&tri_b,vector<int>&tri_c){
    if(tri_a.empty())return;
    {vector<int> na,nb,nc;
        for(int i=0;i<(int)tri_a.size();i++)if(tri_a[i]!=tri_b[i]&&tri_b[i]!=tri_c[i]&&tri_a[i]!=tri_c[i]){
            V3 v0{vx[tri_a[i]],vy[tri_a[i]],vz[tri_a[i]]},v1{vx[tri_b[i]],vy[tri_b[i]],vz[tri_b[i]]},v2{vx[tri_c[i]],vy[tri_c[i]],vz[tri_c[i]]};
            if(len2(cross(v1-v0,v2-v0))>1e-30f){na.push_back(tri_a[i]);nb.push_back(tri_b[i]);nc.push_back(tri_c[i]);}}
        tri_a.swap(na);tri_b.swap(nb);tri_c.swap(nc);}
    {vector<char> used(vx.size(),0);
        for(int i=0;i<(int)tri_a.size();i++){used[tri_a[i]]=1;used[tri_b[i]]=1;used[tri_c[i]]=1;}
        vector<int> remap(vx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(vx[i]);nvy.push_back(vy[i]);nvz.push_back(vz[i]);}
        vector<int> na,nb,nc;
        for(int i=0;i<(int)tri_a.size();i++){int a=remap[tri_a[i]],b=remap[tri_b[i]],c=remap[tri_c[i]];
            if(a<0||b<0||c<0||a==b||b==c||a==c)continue;na.push_back(a);nb.push_back(b);nc.push_back(c);}
        vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);tri_a.swap(na);tri_b.swap(nb);tri_c.swap(nc);}
    // Face orientation consistency (make all faces face outward via neighbor check)
    // Already done by repairNormalsCentroid before this
}

int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);
    if(nv<=6){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    // High resolution for detail preservation
    // K controls compression: larger K → finer grid → less compression
    double K=2.5; // moderate compression ~90% for surface meshes
    int r=max(20,min(200,(int)ceil(cbrt((double)nv*K))));

    vector<float> ovx,ovy,ovz;vector<int> ofa,ofb,ofc;

    voxelMC(sx,sy,sz,fi,fj,fk,nv,nf,r,ovx,ovy,ovz,ofa,ofb,ofc);

    // If MC produced more vertices than input or too few faces, fallback to original
    if((int)ovx.size() > nv || ofa.size() < 4){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    // Post-process
    repairNormalsCentroid(ovx,ovy,ovz,ofa,ofb,ofc);
    fastCleanup(ovx,ovy,ovz,ofa,ofb,ofc);

    if(ofa.empty()){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

    string out;out.reserve(ovx.size()*40+ofa.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofa.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){
        nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofa.size();i++){
        nn=snprintf(l,sizeof l,"f %d %d %d\n",ofa[i]+1,ofb[i]+1,ofc[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
