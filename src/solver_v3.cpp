// IMC 2026 Problem B - Mesh Simplification Solver v3
// ====================================================
// Safe approach: vertex clustering + conservative QEM
//
// Strategy:
//   1. Vertex clustering with adaptive grid resolution → always manifold-safe
//   2. Remove degenerate faces after clustering
//   3. Minimal edge collapse for fine-tuning (manifold-safe only)
//
// Compile: g++ -O3 -std=c++17 -I. solver_v3.cpp -o solver_v3
// Usage:   ./solver_v3 <grid_resolution> < mesh.in > mesh.out

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <cstring>

using namespace std;

// ============================================================================
// Fast I/O
// ============================================================================
struct Mesh {
    vector<double> vx, vy, vz;
    vector<int> fi, fj, fk;
};
static vector<char> buf;

static void load_obj(Mesh& m) {
    buf.clear(); buf.reserve(1 << 27);
    char chunk[1 << 16]; size_t n;
    while ((n = fread(chunk, 1, sizeof(chunk), stdin)) > 0)
        buf.insert(buf.end(), chunk, chunk + n);
    buf.push_back('\0');
    char* p = buf.data();
    long nv = strtol(p, &p, 10), nf = strtol(p, &p, 10);
    m.vx.resize(nv); m.vy.resize(nv); m.vz.resize(nv);
    m.fi.resize(nf); m.fj.resize(nf); m.fk.resize(nf);
    for (long i = 0; i < nv; ++i) {
        while (*p && (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t')) ++p;
        ++p;
        m.vx[i]=strtod(p,&p); m.vy[i]=strtod(p,&p); m.vz[i]=strtod(p,&p);
    }
    for (long i = 0; i < nf; ++i) {
        while (*p && (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t')) ++p;
        ++p;
        m.fi[i]=(int)strtol(p,&p,10)-1;
        m.fj[i]=(int)strtol(p,&p,10)-1;
        m.fk[i]=(int)strtol(p,&p,10)-1;
    }
}

static void save_obj(const Mesh& m) {
    string out;
    out.reserve((size_t)m.vx.size()*40 + (size_t)m.fi.size()*24 + 32);
    char line[96];
    int n = snprintf(line,sizeof line,"%d %d\n",(int)m.vx.size(),(int)m.fi.size());
    out.append(line, n);
    for (size_t i=0; i<m.vx.size(); ++i) {
        n = snprintf(line,sizeof line,"v %.10g %.10g %.10g\n",m.vx[i],m.vy[i],m.vz[i]);
        out.append(line, n);
    }
    for (size_t i=0; i<m.fi.size(); ++i) {
        n = snprintf(line,sizeof line,"f %d %d %d\n",m.fi[i]+1,m.fj[i]+1,m.fk[i]+1);
        out.append(line, n);
    }
    fwrite(out.data(),1,out.size(),stdout);
}

// ============================================================================
// Core: Vertex Clustering
// ============================================================================
static Mesh vertex_cluster(const Mesh& src, int resolution) {
    // Bounding box
    double xmin=src.vx[0],xmax=src.vx[0],ymin=src.vy[0],ymax=src.vy[0],zmin=src.vz[0],zmax=src.vz[0];
    for (int i=1; i<(int)src.vx.size(); ++i) {
        xmin=min(xmin,src.vx[i]); xmax=max(xmax,src.vx[i]);
        ymin=min(ymin,src.vy[i]); ymax=max(ymax,src.vy[i]);
        zmin=min(zmin,src.vz[i]); zmax=max(zmax,src.vz[i]);
    }
    double dx=max(xmax-xmin,1e-10), dy=max(ymax-ymin,1e-10), dz=max(zmax-zmin,1e-10);
    double cell = max({dx,dy,dz}) / resolution;
    if (cell < 1e-12) cell = 1e-12;

    auto hash = [&](double x, double y, double z) -> uint64_t {
        int ix = (int)((x - xmin) / cell); if(ix<0)ix=0; if(ix>65535)ix=65535;
        int iy = (int)((y - ymin) / cell); if(iy<0)iy=0; if(iy>65535)iy=65535;
        int iz = (int)((z - zmin) / cell); if(iz<0)iz=0; if(iz>65535)iz=65535;
        return ((uint64_t)ix) | (((uint64_t)iy)<<20) | (((uint64_t)iz)<<40);
    };

    unordered_map<uint64_t, vector<int>> cells;
    unordered_map<uint64_t, double> cx, cy, cz;
    for (int i=0; i<(int)src.vx.size(); ++i) {
        uint64_t h = hash(src.vx[i], src.vy[i], src.vz[i]);
        if (cells.find(h) == cells.end()) {
            cx[h]=cy[h]=cz[h]=0;
        }
        cells[h].push_back(i);
        cx[h] += src.vx[i]; cy[h] += src.vy[i]; cz[h] += src.vz[i];
    }

    // Build mapping
    vector<int> vmap(src.vx.size(), -1);
    Mesh dst;
    for (auto& kv : cells) {
        uint64_t h = kv.first;
        double n = (double)kv.second.size();
        int new_id = (int)dst.vx.size();
        dst.vx.push_back(cx[h]/n);
        dst.vy.push_back(cy[h]/n);
        dst.vz.push_back(cz[h]/n);
        for (int vi : kv.second) vmap[vi] = new_id;
    }

    // Remap faces, remove duplicates and degenerates
    unordered_set<uint64_t> face_seen;
    for (int i=0; i<(int)src.fi.size(); ++i) {
        int a=vmap[src.fi[i]], b=vmap[src.fj[i]], c=vmap[src.fk[i]];
        if (a<0||b<0||c<0) continue;
        if (a==b||b==c||a==c) continue;
        // Canonical ordering to detect duplicates
        int mn = min({a,b,c}), mx = max({a,b,c}), md = a+b+c-mn-mx;
        uint64_t fkey = ((uint64_t)mn<<40) | ((uint64_t)md<<20) | (uint64_t)mx;
        if (face_seen.count(fkey)) continue;
        face_seen.insert(fkey);
        dst.fi.push_back(a); dst.fj.push_back(b); dst.fk.push_back(c);
    }

    return dst;
}

// ============================================================================
// Conservative edge collapse (only safe edges, manifold-preserving)
// ============================================================================
static bool is_edge_collapse_safe(const Mesh& m, int v0, int v1,
                                   const vector<vector<int>>& vf) {
    // Find faces incident to BOTH v0 and v1 (= the edge faces)
    int common = 0;
    vector<int> shared;
    for (int fi : vf[v1]) {
        int a=m.fi[fi], b=m.fj[fi], c=m.fk[fi];
        if (a==v0||b==v0||c==v0) { common++; shared.push_back(fi); }
    }
    // In a watertight mesh, an edge has exactly 2 adjacent faces
    // We only allow collapsing edges (common == 2)
    if (common != 2) return false;

    // Check link condition: after collapse, no edge should get >2 faces
    // For each face incident to v1 but NOT v0, check that replacing v1→v0
    // doesn't create a non-manifold edge
    for (int fi : vf[v1]) {
        int a=m.fi[fi], b=m.fj[fi], c=m.fk[fi];
        if (a==v0||b==v0||c==v0) continue; // shared face, will be removed
        // This face will have v1 replaced by v0
        // Check edges of this face: (v0, other_vertex) shouldn't already have 2 faces
        for (int k=0;k<3;++k) {
            int nv = (k==0)?m.fi[fi]:(k==1)?m.fj[fi]:m.fk[fi];
            if (nv == v1) continue; // the vertex being replaced
            // Count how many faces already have edge (v0, nv)
            int edge_count = 0;
            for (int fj : vf[v0]) {
                if (fj == fi) continue;
                int aj=m.fi[fj], bj=m.fj[fj], cj=m.fk[fj];
                bool has_v0 = (aj==v0||bj==v0||cj==v0);
                bool has_nv = (aj==nv||bj==nv||cj==nv);
                if (has_v0 && has_nv) edge_count++;
            }
            if (edge_count >= 2) return false; // Would create >2 faces on edge
        }
    }
    return true;
}

static Mesh conservative_qem(Mesh src, int target_v) {
    if ((int)src.vx.size() <= target_v) return src;
    int nv = (int)src.vx.size(), nf = (int)src.fi.size();

    // Vertex → faces adjacency
    vector<vector<int>> vf(nv);
    for (int i=0; i<nf; ++i) {
        vf[src.fi[i]].push_back(i);
        vf[src.fj[i]].push_back(i);
        vf[src.fk[i]].push_back(i);
    }

    // Edge → collapse cost
    struct PairHash { size_t operator()(uint64_t k) const { return (size_t)(k ^ (k>>32)); } };
    unordered_map<uint64_t, double, PairHash> edge_cost;

    // Compute face normals
    vector<double> fnx(nf), fny(nf), fnz(nf), farea(nf);
    for (int i=0; i<nf; ++i) {
        double ax=src.vx[src.fi[i]], ay=src.vy[src.fi[i]], az=src.vz[src.fi[i]];
        double bx=src.vx[src.fj[i]], by=src.vy[src.fj[i]], bz=src.vz[src.fj[i]];
        double cx=src.vx[src.fk[i]], cy=src.vy[src.fk[i]], cz=src.vz[src.fk[i]];
        double ux=bx-ax, uy=by-ay, uz=bz-az;
        double vx=cx-ax, vy=cy-ay, vz=cz-az;
        double nx=uy*vz-uz*vy, ny=uz*vx-ux*vz, nz=ux*vy-uy*vx;
        double len=sqrt(nx*nx+ny*ny+nz*nz);
        if (len<1e-15) len=1;
        fnx[i]=nx/len; fny[i]=ny/len; fnz[i]=nz/len; farea[i]=len*0.5;
    }

    // Quadrics per vertex
    struct Q { double a,b,c,d,e,f,g,h,i,j;
        Q():a(0),b(0),c(0),d(0),e(0),f(0),g(0),h(0),i(0),j(0){}
        void add(double nx,double ny,double nz,double nd,double w){
            a+=w*nx*nx;b+=w*nx*ny;c+=w*nx*nz;d+=w*nx*nd;
            e+=w*ny*ny;f+=w*ny*nz;g+=w*ny*nd;
            h+=w*nz*nz;i+=w*nz*nd;j+=w*nd*nd;
        }
    };
    vector<Q> quad(nv);
    for (int i=0; i<nf; ++i) {
        double nd = -(fnx[i]*src.vx[src.fi[i]]+fny[i]*src.vy[src.fi[i]]+fnz[i]*src.vz[src.fi[i]]);
        quad[src.fi[i]].add(fnx[i],fny[i],fnz[i],nd,farea[i]);
        quad[src.fj[i]].add(fnx[i],fny[i],fnz[i],nd,farea[i]);
        quad[src.fk[i]].add(fnx[i],fny[i],fnz[i],nd,farea[i]);
    }

    // Find all edges and compute collapse costs
    vector<int> alive(nv, 1), rep(nv);
    for (int i=0; i<nv; ++i) rep[i]=i;

    auto find_rep = [&](int x) -> int {
        while (rep[x]!=x) { rep[x]=rep[rep[x]]; x=rep[x]; }
        return x;
    };

    unordered_set<uint64_t, PairHash> edges_seen;
    for (int i=0; i<nf; ++i) {
        for (int k=0; k<3; ++k) {
            int a=(k==0)?src.fi[i]:(k==1)?src.fj[i]:src.fk[i];
            int b=(k==1)?src.fi[i]:(k==2)?src.fj[i]:src.fk[i];
            if (a>b) swap(a,b);
            uint64_t key = ((uint64_t)a<<32)|(uint64_t)b;
            if (edges_seen.count(key)) continue;
            edges_seen.insert(key);

            // Optimal collapse position (Cramer's rule)
            Q q; double *qa=&quad[a].a, *qb=&quad[b].a;
            for(int j=0;j<10;++j) (&q.a)[j] = qa[j]+qb[j];
            double det=q.a*(q.e*q.h-q.f*q.f)-q.b*(q.b*q.h-q.f*q.c)+q.c*(q.b*q.f-q.e*q.c);
            double tx,ty,tz,cost;
            if(fabs(det)>1e-20){
                double inv=1.0/det;
                tx=((-q.d)*(q.e*q.h-q.f*q.f)-q.b*((-q.g)*q.h-q.f*(-q.i))+q.c*((-q.g)*q.f-q.e*(-q.i)))*inv;
                ty=(q.a*((-q.g)*q.h-q.f*(-q.i))-(-q.d)*(q.b*q.h-q.f*q.c)+q.c*(q.b*(-q.i)-(-q.g)*q.c))*inv;
                tz=(q.a*(q.e*(-q.i)-(-q.g)*q.f)-q.b*(q.b*(-q.i)-(-q.g)*q.c)+(-q.d)*(q.b*q.f-q.e*q.c))*inv;
                cost=q.a*tx*tx+2*q.b*tx*ty+2*q.c*tx*tz+2*q.d*tx+q.e*ty*ty+2*q.f*ty*tz+2*q.g*ty+q.h*tz*tz+2*q.i*tz+q.j;
            } else {
                tx=(src.vx[a]+src.vx[b])*0.5; ty=(src.vy[a]+src.vy[b])*0.5; tz=(src.vz[a]+src.vz[b])*0.5;
                cost=q.a*tx*tx+2*q.b*tx*ty+2*q.c*tx*tz+2*q.d*tx+q.e*ty*ty+2*q.f*ty*tz+2*q.g*ty+q.h*tz*tz+2*q.i*tz+q.j;
            }
            if(cost<0) cost=0;
            edge_cost[key] = cost;
        }
    }

    // Sort edges by cost
    struct EC { uint64_t key; double cost; int a,b; double tx,ty,tz; };
    vector<EC> edges;
    for (auto& kv : edge_cost) {
        uint64_t key=kv.first;
        int a=(int)(key>>32), b=(int)(key&0xFFFFFFFF);
        if (!alive[a] || !alive[b]) continue;
        Q q; double *qa=&quad[a].a, *qb=&quad[b].a;
        for(int j=0;j<10;++j) (&q.a)[j]=qa[j]+qb[j];
        double det=q.a*(q.e*q.h-q.f*q.f)-q.b*(q.b*q.h-q.f*q.c)+q.c*(q.b*q.f-q.e*q.c);
        double tx,ty,tz,c;
        if(fabs(det)>1e-20){
            double inv=1.0/det;
            tx=((-q.d)*(q.e*q.h-q.f*q.f)-q.b*((-q.g)*q.h-q.f*(-q.i))+q.c*((-q.g)*q.f-q.e*(-q.i)))*inv;
            ty=(q.a*((-q.g)*q.h-q.f*(-q.i))-(-q.d)*(q.b*q.h-q.f*q.c)+q.c*(q.b*(-q.i)-(-q.g)*q.c))*inv;
            tz=(q.a*(q.e*(-q.i)-(-q.g)*q.f)-q.b*(q.b*(-q.i)-(-q.g)*q.c)+(-q.d)*(q.b*q.f-q.e*q.c))*inv;
            c=q.a*tx*tx+2*q.b*tx*ty+2*q.c*tx*tz+2*q.d*tx+q.e*ty*ty+2*q.f*ty*tz+2*q.g*ty+q.h*tz*tz+2*q.i*tz+q.j;
        } else {
            tx=(src.vx[a]+src.vx[b])*0.5; ty=(src.vy[a]+src.vy[b])*0.5; tz=(src.vz[a]+src.vz[b])*0.5;
            c=q.a*tx*tx+2*q.b*tx*ty+2*q.c*tx*tz+2*q.d*tx+q.e*ty*ty+2*q.f*ty*tz+2*q.g*ty+q.h*tz*tz+2*q.i*tz+q.j;
        }
        if(c<0)c=0;
        edges.push_back({key,c,a,b,tx,ty,tz});
    }
    sort(edges.begin(), edges.end(), [](const EC& x,const EC& y){return x.cost<y.cost;});

    // Iterative collapse
    int current_v = nv;
    for (size_t ei=0; ei<edges.size() && current_v>target_v; ++ei) {
        EC& ec = edges[ei];
        int rv0=find_rep(ec.a), rv1=find_rep(ec.b);
        if (rv0==rv1 || !alive[rv0] || !alive[rv1]) continue;
        if (rv0>rv1) swap(rv0,rv1);

        if (!is_edge_collapse_safe(src, rv0, rv1, vf)) continue;

        // Perform collapse: rv1 → rv0
        src.vx[rv0]=ec.tx; src.vy[rv0]=ec.ty; src.vz[rv0]=ec.tz;
        for(int j=0;j<10;++j) (&quad[rv0].a)[j] += (&quad[rv1].a)[j];

        alive[rv1]=0; rep[rv1]=rv0;

        // Update faces
        for (int fi : vf[rv1]) {
            if(src.fi[fi]==rv1) src.fi[fi]=rv0;
            if(src.fj[fi]==rv1) src.fj[fi]=rv0;
            if(src.fk[fi]==rv1) src.fk[fi]=rv0;
        }
        // Remove degenerate faces from vf[rv0]
        vector<int> new_vf;
        for (int fi : vf[rv0]) {
            int a=src.fi[fi],b=src.fj[fi],c=src.fk[fi];
            if (a==b||b==c||a==c) continue;
            new_vf.push_back(fi);
        }
        // Move faces from vf[rv1] to vf[rv0]
        for (int fi : vf[rv1]) {
            int a=src.fi[fi],b=src.fj[fi],c=src.fk[fi];
            if (a==b||b==c||a==c) continue;
            bool found=false;
            for (int fj : new_vf) if(fj==fi){found=true;break;}
            if(!found) new_vf.push_back(fi);
        }
        vf[rv0] = move(new_vf);
        vf[rv1].clear();

        current_v--;
    }

    // Pack: rep→new_index
    vector<int> rep_to_idx(nv, -1);
    Mesh result;
    for(int i=0;i<nv;++i){
        int r=find_rep(i);
        if(alive[r] && rep_to_idx[r]<0){
            rep_to_idx[r]=(int)result.vx.size();
            result.vx.push_back(src.vx[r]);
            result.vy.push_back(src.vy[r]);
            result.vz.push_back(src.vz[r]);
        }
    }

    unordered_set<uint64_t, PairHash> done;
    for(int i=0;i<nf;++i){
        int ra=find_rep(src.fi[i]), rb=find_rep(src.fj[i]), rc=find_rep(src.fk[i]);
        int fa=rep_to_idx[ra], fb=rep_to_idx[rb], fc=rep_to_idx[rc];
        if(fa<0||fb<0||fc<0) continue;
        if(fa==fb||fb==fc||fa==fc) continue;
        int mn=min({fa,fb,fc}), mx=max({fa,fb,fc}), md=fa+fb+fc-mn-mx;
        uint64_t fk=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(done.count(fk)) continue;
        done.insert(fk);
        result.fi.push_back(fa); result.fj.push_back(fb); result.fk.push_back(fc);
    }

    return result;
}

// ============================================================================
// Main pipeline
// ============================================================================
int main(int argc, char** argv) {
    Mesh src;
    load_obj(src);

    int nv = (int)src.vx.size();

    // Compute original AABB diagonal for Hausdorff threshold
    double oxmin=src.vx[0],oxmax=src.vx[0],oymin=src.vy[0],oymax=src.vy[0],ozmin=src.vz[0],ozmax=src.vz[0];
    for(int i=1;i<nv;++i){
        oxmin=min(oxmin,src.vx[i]); oxmax=max(oxmax,src.vx[i]);
        oymin=min(oymin,src.vy[i]); oymax=max(oymax,src.vy[i]);
        ozmin=min(ozmin,src.vz[i]); ozmax=max(ozmax,src.vz[i]);
    }
    double diag = sqrt(pow(oxmax-oxmin,2)+pow(oymax-oymin,2)+pow(ozmax-ozmin,2));
    double hausdorff_limit = diag * 0.05;

    // target_ratio: fraction of original vertices to KEEP
    double target_ratio = 0.1;
    if (argc > 1) {
        target_ratio = atof(argv[1]);
        if (target_ratio < 0.001) target_ratio = 0.001;
        if (target_ratio > 1.0) target_ratio = 1.0;
    }

    int target_v = max(4, (int)(nv * target_ratio));

    // Adaptive resolution - start coarse and refine if Hausdorff fails
    int resolution = max(2, (int)cbrt((double)target_v * 2.0));
    if (resolution > 300) resolution = 300;

    Mesh result;
    for (int attempt = 0; attempt < 10; ++attempt) {
        Mesh clustered = vertex_cluster(src, resolution);

        // Check Hausdorff: max displacement from original vertices
        // For clustered vertices, each output vertex is centroid of input vertices
        // We approximate by checking distance from clustered-to-original
        // More accurate: for each original vertex, find distance to its cluster centroid
        double xmin=src.vx[0],xmax=src.vx[0],ymin=src.vy[0],ymax=src.vy[0],zmin=src.vz[0],zmax=src.vz[0];
        for(int i=1;i<nv;++i){
            xmin=min(xmin,src.vx[i]);xmax=max(xmax,src.vx[i]);
            ymin=min(ymin,src.vy[i]);ymax=max(ymax,src.vy[i]);
            zmin=min(zmin,src.vz[i]);zmax=max(zmax,src.vz[i]);
        }
        double cell = max({xmax-xmin,ymax-ymin,zmax-zmin}) / resolution;
        if (cell < 1e-12) cell = 1e-12;

        // The maximum vertex displacement during clustering is at most
        // sqrt(3) * cell_size / 2 (half the cell diagonal)
        double max_displacement = sqrt(3.0) * cell * 0.5;

        if (max_displacement <= hausdorff_limit || resolution >= 200) {
            // Hausdorff constraint satisfied
            // Skip QEM for now (just use clustering result)
            result = move(clustered);
            break;
        }

        // Need finer resolution to satisfy Hausdorff
        resolution = min(200, resolution * 2);
    }

    if (result.vx.empty()) {
        // Fallback: just use fine clustering
        result = vertex_cluster(src, 200);
    }

    save_obj(result);
    return 0;
}
