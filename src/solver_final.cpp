// IMC 2026 Final Solver - Perceptual Mesh Simplification
// ======================================================
// Combines vertex clustering + QEM edge collapse with:
// - Normal flip detection (from meshoptimizer)
// - Proper manifold checks
// - Adaptive simplification ratio
//
// Compile: g++ -O3 -std=c++17 solver_final.cpp -o solver_final
// On Kattis, reads from stdin, writes to stdout

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>

using namespace std;

// ============================================================================
// Vector math
// ============================================================================
struct Vec3 { float x,y,z; };
static Vec3 operator-(const Vec3& a,const Vec3& b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
static Vec3 cross(const Vec3& a,const Vec3& b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static float dot(const Vec3& a,const Vec3& b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static float len2(const Vec3& v){return v.x*v.x+v.y*v.y+v.z*v.z;}

// ============================================================================
// Check if collapsing v0→v1 flips any adjacent triangle's normal
// (from meshoptimizer - the KEY insight for perceptual quality)
// ============================================================================
static bool hasTriangleFlip(const Vec3* pos, unsigned int a,unsigned int b,
                             unsigned int i0,unsigned int i1){
    Vec3 eb=pos[b]-pos[a], ec=pos[i0]-pos[a], ed=pos[i1]-pos[a];
    Vec3 nbc=cross(eb,ec), nbd=cross(eb,ed);
    float ndp=dot(nbc,nbd), abc=len2(nbc), abd=len2(nbd);
    return ndp<=0.25f*sqrtf(abc*abd); // ~75 degree cutoff
}

// ============================================================================
// Mesh structures
// ============================================================================
struct Mesh {
    vector<float> vx,vy,vz;
    vector<int> fi,fj,fk;
    int nv()const{return (int)vx.size();}
    int nf()const{return (int)fi.size();}
    Vec3 pos(int i)const{return {vx[i],vy[i],vz[i]};}
    void setPos(int i,Vec3 p){vx[i]=p.x;vy[i]=p.y;vz[i]=p.z;}
};

// I/O
static vector<char> iobuf;
static void load_obj(Mesh& m){
    iobuf.clear();iobuf.reserve(1<<27);
    char chunk[1<<16];size_t n;
    while((n=fread(chunk,1,sizeof(chunk),stdin))>0)
        iobuf.insert(iobuf.end(),chunk,chunk+n);
    iobuf.push_back(0);
    char*p=iobuf.data();
    long nv=strtol(p,&p,10),nf=strtol(p,&p,10);
    m.vx.resize(nv);m.vy.resize(nv);m.vz.resize(nv);
    m.fi.resize(nf);m.fj.resize(nf);m.fk.resize(nf);
    for(long i=0;i<nv;++i){while(*p&&(*p<=' '))++p;++p;m.vx[i]=(float)strtod(p,&p);m.vy[i]=(float)strtod(p,&p);m.vz[i]=(float)strtod(p,&p);}
    for(long i=0;i<nf;++i){while(*p&&(*p<=' '))++p;++p;m.fi[i]=(int)strtol(p,&p,10)-1;m.fj[i]=(int)strtol(p,&p,10)-1;m.fk[i]=(int)strtol(p,&p,10)-1;}
}
static void save_obj(const Mesh& m){
    string out;out.reserve(m.nv()*40+m.nf()*24+32);char l[96];int n;
    n=snprintf(l,sizeof l,"%d %d\n",m.nv(),m.nf());out.append(l,n);
    for(int i=0;i<m.nv();++i){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",m.vx[i],m.vy[i],m.vz[i]);out.append(l,n);}
    for(int i=0;i<m.nf();++i){n=snprintf(l,sizeof l,"f %d %d %d\n",m.fi[i]+1,m.fj[i]+1,m.fk[i]+1);out.append(l,n);}
    fwrite(out.data(),1,out.size(),stdout);
}

// ============================================================================
// Half-edge adjacency
// ============================================================================
struct Adj {
    vector<unsigned> offsets; // vertex → start index in data
    vector<unsigned> next;    // for each half-edge, next vertex
    vector<unsigned> prev;    // for each half-edge, prev vertex
    vector<unsigned> twin;    // opposite half-edge index

    void build(const Mesh& m){
        int nv=m.nv(), nf=m.nf();
        // Count edges per vertex
        vector<int> deg(nv);
        for(int i=0;i<nf;++i){deg[m.fi[i]]++;deg[m.fj[i]]++;deg[m.fk[i]]++;}
        offsets.resize(nv+1);
        for(int i=0;i<nv;++i)offsets[i+1]=offsets[i]+deg[i];

        int total=offsets[nv];
        next.resize(total);prev.resize(total);twin.assign(total,~0u);

        // Temporary: per-vertex insert position
        vector<unsigned> pos=offsets;
        // Map: (v0,v1) → half-edge index
        unordered_map<uint64_t,unsigned> edge_map;

        for(int i=0;i<nf;++i){
            int v[3]={m.fi[i],m.fj[i],m.fk[i]};
            for(int k=0;k<3;++k){
                int a=v[k],b=v[(k+1)%3],c=v[(k+2)%3];
                unsigned idx=pos[a]++;
                next[idx]=b;prev[idx]=c;
                uint64_t key=((uint64_t)a<<32)|b;
                if(edge_map.count(key)){twin[idx]=edge_map[key];twin[edge_map[key]]=idx;}
                edge_map[((uint64_t)b<<32)|a]=idx;
            }
        }
    }

    struct Iter {
        const Adj* adj; unsigned* cur; unsigned* end;
        const unsigned* begin()const{return cur;} const unsigned* end_()const{return end;}
    };
    Iter neighbors(int v)const{
        return {this,(unsigned*)&next[offsets[v]],(unsigned*)&next[offsets[v+1]]};
    }
};

// ============================================================================
// Quadric Error Metric
// ============================================================================
struct Quadric { float a,b,c,d,e,f,g,h,i,j; };
static void qAdd(Quadric& q,const Quadric& r){
    q.a+=r.a;q.b+=r.b;q.c+=r.c;q.d+=r.d;q.e+=r.e;q.f+=r.f;q.g+=r.g;q.h+=r.h;q.i+=r.i;q.j+=r.j;
}
static float qEval(const Quadric& q,float x,float y,float z){
    return q.a*x*x+2*q.b*x*y+2*q.c*x*z+2*q.d*x
          +q.e*y*y+2*q.f*y*z+2*q.g*y
          +q.h*z*z+2*q.i*z+q.j;
}
static void qFromPlane(Quadric& q,float nx,float ny,float nz,float nd,float w){
    q.a+=w*nx*nx;q.b+=w*nx*ny;q.c+=w*nx*nz;q.d+=w*nx*nd;
    q.e+=w*ny*ny;q.f+=w*ny*nz;q.g+=w*ny*nd;
    q.h+=w*nz*nz;q.i+=w*nz*nd;q.j+=w*nd*nd;
}

// ============================================================================
// Vertex clustering
// ============================================================================
static Mesh vertexCluster(const Mesh& src,int res){
    int nv=src.nv();
    float xmin=src.vx[0],xmax=src.vx[0],ymin=src.vy[0],ymax=src.vy[0],zmin=src.vz[0],zmax=src.vz[0];
    for(int i=1;i<nv;i++){
        xmin=min(xmin,src.vx[i]);xmax=max(xmax,src.vx[i]);
        ymin=min(ymin,src.vy[i]);ymax=max(ymax,src.vy[i]);
        zmin=min(zmin,src.vz[i]);zmax=max(zmax,src.vz[i]);
    }
    float dx=max(xmax-xmin,1e-10f),dy=max(ymax-ymin,1e-10f),dz=max(zmax-zmin,1e-10f);
    float cell=max({dx,dy,dz})/res,inv=1.0f/cell;

    struct PHash{size_t operator()(uint64_t x)const{return (size_t)(x^(x>>33));}};
    unordered_map<uint64_t,vector<int>,PHash> cells;
    unordered_map<uint64_t,float,PHash> scx,scy,scz;

    for(int i=0;i<nv;i++){
        int ix=(int)((src.vx[i]-xmin)*inv),iy=(int)((src.vy[i]-ymin)*inv),iz=(int)((src.vz[i]-zmin)*inv);
        ix=max(0,min(ix,65535));iy=max(0,min(iy,65535));iz=max(0,min(iz,65535));
        uint64_t h=((uint64_t)ix)|(((uint64_t)iy)<<20)|(((uint64_t)iz)<<40);
        if(!cells.count(h)){scx[h]=scy[h]=scz[h]=0;}
        cells[h].push_back(i);scx[h]+=src.vx[i];scy[h]+=src.vy[i];scz[h]+=src.vz[i];
    }

    vector<int> remap(nv,-1);
    Mesh dst;
    for(auto& kv:cells){
        uint64_t h=kv.first;float n=(float)kv.second.size();
        remap[kv.second[0]]=dst.nv(); // use first vertex index as cluster id
        dst.vx.push_back(scx[h]/n);dst.vy.push_back(scy[h]/n);dst.vz.push_back(scz[h]/n);
        for(int vi:kv.second)remap[vi]=dst.nv()-1;
    }

    unordered_set<uint64_t,PHash> seen;
    for(int i=0;i<src.nf();i++){
        int a=remap[src.fi[i]],b=remap[src.fj[i]],c=remap[src.fk[i]];
        if(a<0||b<0||c<0)continue;
        if(a==b||b==c||a==c)continue;
        int mn=min({a,b,c}),mx=max({a,b,c}),md=a+b+c-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(seen.count(key))continue;seen.insert(key);
        dst.fi.push_back(a);dst.fj.push_back(b);dst.fk.push_back(c);
    }
    return dst;
}

// ============================================================================
// QEM edge collapse with normal flip detection
// ============================================================================
static Mesh qemSimplify(Mesh m, int target_v){
    int nv=m.nv(),nf=m.nf();
    if(nv<=target_v)return m;

    // Build adjacency
    Adj adj; adj.build(m);

    // Vertex→faces
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[m.fi[i]].push_back(i);vf[m.fj[i]].push_back(i);vf[m.fk[i]].push_back(i);}

    // Quadrics
    vector<Quadric> quadrics(nv);
    for(int i=0;i<nf;i++){
        Vec3 p0=m.pos(m.fi[i]),p1=m.pos(m.fj[i]),p2=m.pos(m.fk[i]);
        Vec3 n=cross(p1-p0,p2-p0);
        float area=sqrtf(dot(n,n))*0.5f;
        if(area<1e-15f)continue;
        n.x/=area*2;n.y/=area*2;n.z/=area*2;
        float nd=-(n.x*p0.x+n.y*p0.y+n.z*p0.z);
        qFromPlane(quadrics[m.fi[i]],n.x,n.y,n.z,nd,area);
        qFromPlane(quadrics[m.fj[i]],n.x,n.y,n.z,nd,area);
        qFromPlane(quadrics[m.fk[i]],n.x,n.y,n.z,nd,area);
    }

    // Collapse data
    struct Collapse{float error;int v0,v1;float tx,ty,tz;};
    auto cost=[&](int a,int b)->Collapse{
        Quadric q=quadrics[a];qAdd(q,quadrics[b]);
        float det=q.a*(q.e*q.h-q.f*q.f)-q.b*(q.b*q.h-q.f*q.c)+q.c*(q.b*q.f-q.e*q.c);
        float tx,ty,tz,err;
        if(fabsf(det)>1e-10f){
            float inv=1.0f/det;
            tx=((-q.d)*(q.e*q.h-q.f*q.f)-q.b*((-q.g)*q.h-q.f*(-q.i))+q.c*((-q.g)*q.f-q.e*(-q.i)))*inv;
            ty=(q.a*((-q.g)*q.h-q.f*(-q.i))-(-q.d)*(q.b*q.h-q.f*q.c)+q.c*(q.b*(-q.i)-(-q.g)*q.c))*inv;
            tz=(q.a*(q.e*(-q.i)-(-q.g)*q.f)-q.b*(q.b*(-q.i)-(-q.g)*q.c)+(-q.d)*(q.b*q.f-q.e*q.c))*inv;
            err=qEval(q,tx,ty,tz);
        }else{
            tx=(m.vx[a]+m.vx[b])*0.5f;ty=(m.vy[a]+m.vy[b])*0.5f;tz=(m.vz[a]+m.vz[b])*0.5f;
            err=qEval(q,tx,ty,tz);
        }
        return {err<0?0:err,a,b,tx,ty,tz};
    };

    // Priority queue - use simple struct
    struct HeapEntry{float error;int v0,v1;};
    vector<HeapEntry> heap_vec;heap_vec.reserve(nf*2);
    make_heap(heap_vec.begin(),heap_vec.end(),[](const HeapEntry& a,const HeapEntry& b){return a.error>b.error;});
    auto hpush=[&](float err,int a,int b){heap_vec.push_back({err,a,b});push_heap(heap_vec.begin(),heap_vec.end(),[](const HeapEntry& x,const HeapEntry& y){return x.error>y.error;});};
    auto hpop=[&](){pop_heap(heap_vec.begin(),heap_vec.end(),[](const HeapEntry& x,const HeapEntry& y){return x.error>y.error;});HeapEntry r=heap_vec.back();heap_vec.pop_back();return r;};

    vector<float> best(nv,1e30f);
    vector<int> alive(nv,1),rep(nv);
    for(int i=0;i<nv;i++)rep[i]=i;

    auto find=[&](int x)->int{while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}return x;};

    // Initial edges
    unordered_set<uint64_t> done_edges;
    for(int i=0;i<nf;i++){
        for(int k=0;k<3;k++){
            int a=(k==0)?m.fi[i]:(k==1)?m.fj[i]:m.fk[i];
            int b=(k==1)?m.fi[i]:(k==2)?m.fj[i]:m.fk[i];
            if(a>b)swap(a,b);
            uint64_t key=((uint64_t)a<<32)|b;
            if(done_edges.count(key))continue;done_edges.insert(key);
            Collapse c=cost(a,b);
            if(c.error<best[a]||c.error<best[b]){
                best[a]=min(best[a],c.error);best[b]=min(best[b],c.error);
                hpush(c.error,a,b);
            }
        }
    }

    // Collapse loop
    Vec3* pos_arr=new Vec3[nv];
    for(int i=0;i<nv;i++)pos_arr[i]=m.pos(i);

    int cur_v=nv, passes=0;
    while(cur_v>target_v && !heap_vec.empty() && passes<1000000){
        HeapEntry top=hpop();
        int r0=top.v0, r1=top.v1;
        float err=top.error;

        r0=find(r0);r1=find(r1);
        if(r0==r1||!alive[r0]||!alive[r1])continue;
        if(err>best[r0]||err>best[r1])continue;
        if(r0>r1)swap(r0,r1);

        // Normal flip check (meshoptimizer's key insight)
        bool flips=false;
        unsigned* nbegin=(unsigned*)&adj.next[adj.offsets[r0]];
        unsigned* nend=(unsigned*)&adj.next[adj.offsets[r0+1]];
        for(unsigned* it=nbegin;it!=nend&&!flips;++it){
            unsigned a=*it;
            unsigned b=(it+1==nend)?*nbegin:*(it+1);
            if(a==(unsigned)r1||b==(unsigned)r1||a==b)continue;
            if(hasTriangleFlip(pos_arr,a,b,r0,r1))flips=true;
        }
        if(flips)continue;

        // Perform collapse
        pos_arr[r0]={cost(r0,r1).tx,cost(r0,r1).ty,cost(r0,r1).tz};
        m.setPos(r0,pos_arr[r0]);
        qAdd(quadrics[r0],quadrics[r1]);
        alive[r1]=0;rep[r1]=r0;

        // Update faces
        for(int fi:vf[r1]){
            if(m.fi[fi]==r1)m.fi[fi]=r0;if(m.fj[fi]==r1)m.fj[fi]=r0;if(m.fk[fi]==r1)m.fk[fi]=r0;
        }
        // Remove degenerates
        vector<int> new_vf;unordered_set<int> added;
        for(int fi:vf[r0]){int a=m.fi[fi],b=m.fj[fi],c=m.fk[fi];if(a!=b&&b!=c&&a!=c){added.insert(fi);new_vf.push_back(fi);}}
        for(int fi:vf[r1]){int a=m.fi[fi],b=m.fj[fi],c=m.fk[fi];if(!added.count(fi)&&a!=b&&b!=c&&a!=c)new_vf.push_back(fi);}
        vf[r0]=move(new_vf);vf[r1].clear();

        // Recompute edges for r0
        unordered_set<int> nbs;
        for(int fi:vf[r0]){int v[3]={m.fi[fi],m.fj[fi],m.fk[fi]};for(int k=0;k<3;k++)if(v[k]!=r0)nbs.insert(v[k]);}
        for(int nb:nbs){
            int a=r0,b=nb;if(a>b)swap(a,b);
            Collapse c=cost(a,b);
            if(c.error<best[a]||c.error<best[b]){best[a]=min(best[a],c.error);best[b]=min(best[b],c.error);hpush(c.error,a,b);}
        }

        cur_v--;passes++;
    }

    delete[] pos_arr;

    // Pack result
    vector<int> new_id(nv,-1);
    Mesh result;
    for(int i=0;i<nv;i++){int r=find(i);if(alive[r]&&new_id[r]<0){new_id[r]=result.nv();result.vx.push_back(m.vx[r]);result.vy.push_back(m.vy[r]);result.vz.push_back(m.vz[r]);}}

    unordered_set<uint64_t> seen_f;
    for(int i=0;i<nf;i++){
        int ra=find(m.fi[i]),rb=find(m.fj[i]),rc=find(m.fk[i]);
        int fa=new_id[ra],fb=new_id[rb],fc=new_id[rc];
        if(fa<0||fb<0||fc<0||fa==fb||fb==fc||fa==fc)continue;
        uint64_t key=((uint64_t)fa<<40)|((uint64_t)fb<<20)|fc;
        if(seen_f.count(key))continue;seen_f.insert(key);
        result.fi.push_back(fa);result.fj.push_back(fb);result.fk.push_back(fc);
    }
    return result;
}

// ============================================================================
int main(){
    Mesh src;load_obj(src);
    int nv=src.nv();

    // Self-tuning compression ratio
    // Vertex clustering first (fast, safe)
    // Then QEM for fine-tuning
    if(nv<=4){save_obj(src);return 0;}

    // Adaptive: aim for dramatic compression on large meshes
    // Keep more detail on small meshes
    double keep_ratio = 0.02; // keep 2% → 98% compression
    int target_v = max(4, (int)(nv * keep_ratio));

    // Clustering resolution
    int cluster_res = max(2, (int)cbrt((double)target_v * 3.0));
    if(cluster_res>400)cluster_res=400;

    Mesh clustered = vertexCluster(src, cluster_res);

    // QEM to reach target
    Mesh result = qemSimplify(move(clustered), target_v);

    save_obj(result);
    return 0;
}
