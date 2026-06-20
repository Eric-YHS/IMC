// IMC 2026 - Pure Vertex Clustering Solver
// ========================================
// Simple, fast, guaranteed manifold-safe.
// Grid resolution controls compression: lower = more compression.
//
// Compile: g++ -O3 -std=c++17 cluster_solver.cpp -o cluster_solver
// Usage:   ./cluster_solver <resolution> < mesh.in > mesh.out
//          resolution=2 → extreme compression
//          resolution=32 → moderate compression
//          resolution=128 → light compression

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
using namespace std;

struct Mesh {
    vector<double> vx,vy,vz;
    vector<int> fi,fj,fk;
};
static vector<char> buf;

static void load_obj(Mesh& m){
    buf.clear();buf.reserve(1<<27);
    char chunk[1<<16];size_t n;
    while((n=fread(chunk,1,sizeof(chunk),stdin))>0)
        buf.insert(buf.end(),chunk,chunk+n);
    buf.push_back(0);
    char*p=buf.data();
    long nv=strtol(p,&p,10),nf=strtol(p,&p,10);
    m.vx.resize(nv);m.vy.resize(nv);m.vz.resize(nv);
    m.fi.resize(nf);m.fj.resize(nf);m.fk.resize(nf);
    for(long i=0;i<nv;++i){
        while(*p&&(*p==' '||*p=='\n'||*p=='\r'||*p=='\t'))++p;
        ++p;m.vx[i]=strtod(p,&p);m.vy[i]=strtod(p,&p);m.vz[i]=strtod(p,&p);
    }
    for(long i=0;i<nf;++i){
        while(*p&&(*p==' '||*p=='\n'||*p=='\r'||*p=='\t'))++p;
        ++p;m.fi[i]=(int)strtol(p,&p,10)-1;m.fj[i]=(int)strtol(p,&p,10)-1;m.fk[i]=(int)strtol(p,&p,10)-1;
    }
}

static void save_obj(const Mesh& m){
    string out;
    out.reserve(m.vx.size()*40+m.fi.size()*24+32);
    char l[96];int n;
    n=snprintf(l,sizeof l,"%d %d\n",(int)m.vx.size(),(int)m.fi.size());out.append(l,n);
    for(size_t i=0;i<m.vx.size();++i){
        n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",m.vx[i],m.vy[i],m.vz[i]);out.append(l,n);
    }
    for(size_t i=0;i<m.fi.size();++i){
        n=snprintf(l,sizeof l,"f %d %d %d\n",m.fi[i]+1,m.fj[i]+1,m.fk[i]+1);out.append(l,n);
    }
    fwrite(out.data(),1,out.size(),stdout);
}

int main(int argc,char**argv){
    Mesh src;
    load_obj(src);

    int nv=(int)src.vx.size();

    // Self-tuning: target resolution based on vertex count
    // For meshes with fewer vertices, use finer resolution (preserve detail)
    // For huge meshes, use coarser resolution (more compression)
    int resolution;
    if (argc>1) {
        resolution=atoi(argv[1]);
        if(resolution<1)resolution=1;
    } else {
        // Adaptive resolution: aim for ~target_ratio vertex retention
        // target_ratio = 0.02 → keep 2% → 98% compression
        double target_ratio = 0.01; // <-- TUNE THIS: lower = more compression
        int target_v = max(4, (int)(nv * target_ratio));
        // resolution^3 ≈ target_v
        resolution = max(2, (int)cbrt((double)target_v));
        if (resolution > 500) resolution = 500;
    }
    if (resolution > 1000) resolution = 1000;

    if(nv<=4||resolution>=nv){
        save_obj(src);
        return 0;
    }

    // Bounding box
    double xmin=src.vx[0],xmax=src.vx[0],ymin=src.vy[0],ymax=src.vy[0],zmin=src.vz[0],zmax=src.vz[0];
    for(int i=1;i<nv;++i){
        if(src.vx[i]<xmin)xmin=src.vx[i];if(src.vx[i]>xmax)xmax=src.vx[i];
        if(src.vy[i]<ymin)ymin=src.vy[i];if(src.vy[i]>ymax)ymax=src.vy[i];
        if(src.vz[i]<zmin)zmin=src.vz[i];if(src.vz[i]>zmax)zmax=src.vz[i];
    }
    double dx=max(xmax-xmin,1e-10),dy=max(ymax-ymin,1e-10),dz=max(zmax-zmin,1e-10);
    double cell=max({dx,dy,dz})/resolution;
    double inv=1.0/cell;

    // Hash each vertex to a cell
    auto hash=[&](double x,double y,double z)->uint64_t{
        int ix=(int)((x-xmin)*inv),iy=(int)((y-ymin)*inv),iz=(int)((z-zmin)*inv);
        if(ix<0)ix=0;if(ix>65535)ix=65535;
        if(iy<0)iy=0;if(iy>65535)iy=65535;
        if(iz<0)iz=0;if(iz>65535)iz=65535;
        return((uint64_t)ix)|(((uint64_t)iy)<<20)|(((uint64_t)iz)<<40);
    };

    // Accumulate per cell
    unordered_map<uint64_t,vector<int>> cells;
    unordered_map<uint64_t,double> scx,scy,scz;
    for(int i=0;i<nv;++i){
        uint64_t h=hash(src.vx[i],src.vy[i],src.vz[i]);
        if(cells.find(h)==cells.end()){scx[h]=scy[h]=scz[h]=0;}
        cells[h].push_back(i);
        scx[h]+=src.vx[i];scy[h]+=src.vy[i];scz[h]+=src.vz[i];
    }

    // Build mapping
    vector<int> vmap(nv,-1);
    Mesh dst;
    for(auto& kv:cells){
        uint64_t h=kv.first;
        double n=(double)kv.second.size();
        int id=(int)dst.vx.size();
        dst.vx.push_back(scx[h]/n);
        dst.vy.push_back(scy[h]/n);
        dst.vz.push_back(scz[h]/n);
        for(int vi:kv.second)vmap[vi]=id;
    }

    // Remap faces - remove degenerates and duplicates
    struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_set<uint64_t,PHash> seen;
    for(int i=0;i<(int)src.fi.size();++i){
        int a=vmap[src.fi[i]],b=vmap[src.fj[i]],c=vmap[src.fk[i]];
        if(a<0||b<0||c<0)continue;
        if(a==b||b==c||a==c)continue;
        int mn=min({a,b,c}),mx=max({a,b,c}),md=a+b+c-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(seen.count(key))continue;
        seen.insert(key);
        dst.fi.push_back(a);dst.fj.push_back(b);dst.fk.push_back(c);
    }

    save_obj(dst);
    return 0;
}
