// IMC 2026 Solver v29 - Vertex Clustering + Normal Repair
//
// Strategy:
// 1. Place uniform 3D grid over mesh
// 2. Cluster vertices in each cell → one representative vertex per cell
// 3. Remap faces to representative vertices
// 4. Remove degenerate/duplicate faces
// 5. Repair normals using mesh centroid heuristic
//
// Key advantage over QEM: vertex clustering achieves ANY target vertex count
// regardless of link condition. The grid resolution directly controls compression.
//
// Compile: g++ -O3 -std=c++17 qem_v29.cpp -o qem_v29

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <array>
#include <unordered_map>
#include <unordered_set>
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

// Vertex clustering: grid-based vertex grouping
static void vertexClustering(
    const float*vx,const float*vy,const float*vz,
    const int*fi,const int*fj,const int*fk,
    int nv,int nf,int r,
    vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
    vector<int>&ofi,vector<int>&ofj,vector<int>&ofk)
{
    // Compute AABB
    float xmin=vx[0],xmax=vx[0],ymin=vy[0],ymax=vy[0],zmin=vz[0],zmax=vz[0];
    for(int i=1;i<nv;i++){
        if(vx[i]<xmin)xmin=vx[i];if(vx[i]>xmax)xmax=vx[i];
        if(vy[i]<ymin)ymin=vy[i];if(vy[i]>ymax)ymax=vy[i];
        if(vz[i]<zmin)zmin=vz[i];if(vz[i]>zmax)zmax=vz[i];
    }
    float dx=max(xmax-xmin,1e-10f),dy=max(ymax-ymin,1e-10f),dz=max(zmax-zmin,1e-10f);
    float margin=max({dx,dy,dz})*0.01f;
    xmin-=margin;xmax+=margin;ymin-=margin;ymax+=margin;zmin-=margin;zmax+=margin;
    dx=xmax-xmin;dy=ymax-ymin;dz=zmax-zmin;

    // Uniform grid: r cells per dimension
    int rx=r,ry=r,rz=r;
    float cw=dx/rx,ch=dy/ry,cd=dz/rz;

    // Hash each vertex to a grid cell, accumulate positions for mean
    struct CellKey{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    struct CellInfo{int cnt=0;float sx=0,sy=0,sz=0;};
    unordered_map<uint64_t,CellInfo,CellKey> cell_data;

    for(int i=0;i<nv;i++){
        int cx=(int)((vx[i]-xmin)/cw),cy=(int)((vy[i]-ymin)/ch),cz=(int)((vz[i]-zmin)/cd);
        if(cx<0)cx=0;if(cx>=rx)cx=rx-1;if(cy<0)cy=0;if(cy>=ry)cy=ry-1;if(cz<0)cz=0;if(cz>=rz)cz=rz-1;
        uint64_t key=((uint64_t)(uint32_t)cx<<40)|((uint64_t)(uint32_t)cy<<20)|(uint32_t)cz;
        auto& entry=cell_data[key];
        entry.cnt++;
        entry.sx+=vx[i];entry.sy+=vy[i];entry.sz+=vz[i];
    }

    // Create representative vertex per occupied cell (mean position)
    unordered_map<uint64_t,int,CellKey> cell_to_v;
    for(auto& p:cell_data){
        float mx=p.second.sx/p.second.cnt,my=p.second.sy/p.second.cnt,mz=p.second.sz/p.second.cnt;
        int vid=(int)ovx.size();
        ovx.push_back(mx);ovy.push_back(my);ovz.push_back(mz);
        cell_to_v[p.first]=vid;
    }

    // Remap faces
    for(int i=0;i<nf;i++){
        // Map each face vertex to its cell's representative
        int a=fi[i],b=fj[i],c=fk[i];
        int cxa=(int)((vx[a]-xmin)/cw),cya=(int)((vy[a]-ymin)/ch),cza=(int)((vz[a]-zmin)/cd);
        int cxb=(int)((vx[b]-xmin)/cw),cyb=(int)((vy[b]-ymin)/ch),czb=(int)((vz[b]-zmin)/cd);
        int cxc=(int)((vx[c]-xmin)/cw),cyc=(int)((vy[c]-ymin)/ch),czc=(int)((vz[c]-zmin)/cd);
        if(cxa<0)cxa=0;if(cxa>=rx)cxa=rx-1;if(cya<0)cya=0;if(cya>=ry)cya=ry-1;if(cza<0)cza=0;if(cza>=rz)cza=rz-1;
        if(cxb<0)cxb=0;if(cxb>=rx)cxb=rx-1;if(cyb<0)cyb=0;if(cyb>=ry)cyb=ry-1;if(czb<0)czb=0;if(czb>=rz)czb=rz-1;
        if(cxc<0)cxc=0;if(cxc>=rx)cxc=rx-1;if(cyc<0)cyc=0;if(cyc>=ry)cyc=ry-1;if(czc<0)czc=0;if(czc>=rz)czc=rz-1;

        uint64_t ka=((uint64_t)(uint32_t)cxa<<40)|((uint64_t)(uint32_t)cya<<20)|(uint32_t)cza;
        uint64_t kb=((uint64_t)(uint32_t)cxb<<40)|((uint64_t)(uint32_t)cyb<<20)|(uint32_t)czb;
        uint64_t kc=((uint64_t)(uint32_t)cxc<<40)|((uint64_t)(uint32_t)cyc<<20)|(uint32_t)czc;

        auto ita=cell_to_v.find(ka),itb=cell_to_v.find(kb),itc=cell_to_v.find(kc);
        if(ita==cell_to_v.end()||itb==cell_to_v.end()||itc==cell_to_v.end())continue;

        int na=ita->second,nb=itb->second,nc=itc->second;
        if(na==nb||nb==nc||na==nc)continue; // degenerate

        ofi.push_back(na);ofj.push_back(nb);ofk.push_back(nc);
    }

    // Deduplicate faces
    {
        struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
        unordered_set<uint64_t,PHash> seen;
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]}),md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
            uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
            if(!seen.count(key)){seen.insert(key);nfi.push_back(ofi[i]);nfj.push_back(ofj[i]);nfk.push_back(ofk[i]);}
        }
        ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    }

    // Remove orphan vertices
    {
        vector<char> used(ovx.size(),0);
        for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
        vector<int> remap(ovx.size(),-1);
        vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
            if(a==b||b==c||a==c)continue;
            nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
        }
        ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);
        ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    }

    // Fix normals using mesh centroid heuristic
    if(!ofi.empty()){
        float cx=0,cy=0,cz=0;
        for(int i=0;i<(int)ovx.size();i++){cx+=ovx[i];cy+=ovy[i];cz+=ovz[i];}
        cx/=ovx.size();cy/=ovx.size();cz/=ovx.size();

        for(int i=0;i<(int)ofi.size();i++){
            int a=ofi[i],b=ofj[i],c=ofk[i];
            float fcx=(ovx[a]+ovx[b]+ovx[c])/3.0f;
            float fcy=(ovy[a]+ovy[b]+ovy[c])/3.0f;
            float fcz=(ovz[a]+ovz[b]+ovz[c])/3.0f;
            V3 n=cross(V3{ovx[b]-ovx[a],ovy[b]-ovy[a],ovz[b]-ovz[a]},
                      V3{ovx[c]-ovx[b],ovy[c]-ovy[b],ovz[c]-ovz[b]});
            V3 to_centroid{fcx-cx,fcy-cy,fcz-cz};
            if(dot(n,to_centroid)>0){swap(ofj[i],ofk[i]);}
        }
    }
}

int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);

    if(nv<=4){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    // Aggressive keep ratios
    double keep_ratio;
    if(nv>500000)       keep_ratio=0.004;
    else if(nv>100000)  keep_ratio=0.008;
    else if(nv>10000)   keep_ratio=0.025;
    else if(nv>5000)    keep_ratio=0.040;
    else if(nv>1000)    keep_ratio=0.060;
    else if(nv>100)     keep_ratio=0.15;
    else                keep_ratio=0.50;

    int target_v = max(8, (int)(nv * keep_ratio));

    // Grid resolution: roughly cubic root of target × 3 (for surface meshes)
    int r = max(4, min(200, (int)cbrt((double)target_v * 3.0)));
    // But ensure r is at least enough for basic surface fidelity
    if(r < 6) r = 6;
    if(target_v > 10000 && r < 20) r = 20;

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;

    vertexClustering(sx,sy,sz,fi,fj,fk,nv,nf,r,ovx,ovy,ovz,ofi,ofj,ofk);

    // Fallback
    if(ofi.empty()){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

    // Final orphan cleanup
    {
        vector<char> used(ovx.size(),0);
        for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
        vector<int> remap(ovx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
            if(a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
        ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    }

    // Remove zero-area faces
    {
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            V3 v0{ovx[ofi[i]],ovy[ofi[i]],ovz[ofi[i]]};
            V3 v1{ovx[ofj[i]],ovy[ofj[i]],ovz[ofj[i]]};
            V3 v2{ovx[ofk[i]],ovy[ofk[i]],ovz[ofk[i]]};
            if(len2(cross(v1-v0,v2-v0))>1e-30f){nfi.push_back(ofi[i]);nfj.push_back(ofj[i]);nfk.push_back(ofk[i]);}
        }
        ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    }

    // Deduplicate again
    {
        struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
        unordered_set<uint64_t,PHash> seen;
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]}),md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
            uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
            if(!seen.count(key)){seen.insert(key);nfi.push_back(ofi[i]);nfj.push_back(ofj[i]);nfk.push_back(ofk[i]);}
        }
        ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    }

    // Output
    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){
        nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);
    }
    for(int i=0;i<(int)ofi.size();i++){
        nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);
    }
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
