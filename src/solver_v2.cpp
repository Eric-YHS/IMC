// IMC 2026 Problem B - Mesh Simplification Solver v2
// ====================================================
// Multi-strategy: vertex clustering (fast) + QEM edge collapse
//
// Strategy:
//   1. Compute mesh bounding box and partition into grid cells
//   2. Merge vertices within each cell (keeping cell center)
//   3. Remove degenerate faces
//   4. QEM-based edge collapse for fine-grained simplification
//   5. Output simplified mesh
//
// Compile: g++ -O3 -I. solver_v2.cpp -o solver_v2
// Usage:   ./solver_v2 <target_ratio> < mesh.in > mesh.out

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <string>
#include <vector>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <cstring>
#include <cstdint>

using namespace std;

// ============================================================================
// Mesh structures
// ============================================================================
struct Mesh {
    vector<double> vx, vy, vz;  // vertices
    vector<int>    fi, fj, fk;  // faces (0-indexed)

    int nv() const { return (int)vx.size(); }
    int nf() const { return (int)fi.size(); }
};

// ============================================================================
// Fast I/O
// ============================================================================
static vector<char> slurp_stdin() {
    vector<char> buf; buf.reserve(1 << 27);
    char chunk[1 << 16]; size_t n;
    while ((n = fread(chunk, 1, sizeof(chunk), stdin)) > 0)
        buf.insert(buf.end(), chunk, chunk + n);
    buf.push_back('\0');
    return buf;
}

static Mesh load_obj() {
    vector<char> buf = slurp_stdin();
    char* p = buf.data();
    long nv = strtol(p, &p, 10), nf = strtol(p, &p, 10);
    Mesh m;
    m.vx.resize(nv); m.vy.resize(nv); m.vz.resize(nv);
    m.fi.resize(nf); m.fj.resize(nf); m.fk.resize(nf);
    for (long i = 0; i < nv; ++i) {
        while (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t') ++p;
        ++p; // skip 'v'
        m.vx[i]=strtod(p,&p); m.vy[i]=strtod(p,&p); m.vz[i]=strtod(p,&p);
    }
    for (long i = 0; i < nf; ++i) {
        while (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t') ++p;
        ++p; // skip 'f'
        m.fi[i]=(int)strtol(p,&p,10)-1;
        m.fj[i]=(int)strtol(p,&p,10)-1;
        m.fk[i]=(int)strtol(p,&p,10)-1;
    }
    return m;
}

static void save_obj(const Mesh& m) {
    string out;
    out.reserve((size_t)m.nv()*40 + (size_t)m.nf()*24 + 32);
    char line[96];
    out.append(line, snprintf(line,sizeof line,"%d %d\n",m.nv(),m.nf()));
    for (int i=0; i<m.nv(); ++i)
        out.append(line, snprintf(line,sizeof line,"v %.10g %.10g %.10g\n",m.vx[i],m.vy[i],m.vz[i]));
    for (int i=0; i<m.nf(); ++i)
        out.append(line, snprintf(line,sizeof line,"f %d %d %d\n",m.fi[i]+1,m.fj[i]+1,m.fk[i]+1));
    fwrite(out.data(),1,out.size(),stdout);
}

// ============================================================================
// Vertex clustering: merge vertices in same grid cell
// ============================================================================
static Mesh vertex_cluster(const Mesh& src, int resolution) {
    if (src.nv() == 0) return src;

    // Compute bounding box
    double xmin=src.vx[0], xmax=src.vx[0];
    double ymin=src.vy[0], ymax=src.vy[0];
    double zmin=src.vz[0], zmax=src.vz[0];
    for (int i=1; i<src.nv(); ++i) {
        xmin=min(xmin,src.vx[i]); xmax=max(xmax,src.vx[i]);
        ymin=min(ymin,src.vy[i]); ymax=max(ymax,src.vy[i]);
        zmin=min(zmin,src.vz[i]); zmax=max(zmax,src.vz[i]);
    }

    double dx=xmax-xmin, dy=ymax-ymin, dz=zmax-zmin;
    if (dx<1e-10) dx=1; if (dy<1e-10) dy=1; if (dz<1e-10) dz=1;

    double cell_size = max({dx,dy,dz}) / resolution;
    if (cell_size < 1e-12) cell_size = 1e-12;
    double inv_cell = 1.0 / cell_size;

    // Map each vertex to a grid cell
    auto cell_key = [&](int vi) -> uint64_t {
        int ix = (int)floor((src.vx[vi]-xmin)*inv_cell);
        int iy = (int)floor((src.vy[vi]-ymin)*inv_cell);
        int iz = (int)floor((src.vz[vi]-zmin)*inv_cell);
        // Clamp to avoid overflow
        ix = max(0, min(ix, 65535));
        iy = max(0, min(iy, 65535));
        iz = max(0, min(iz, 65535));
        return ((uint64_t)ix) | (((uint64_t)iy) << 16) | (((uint64_t)iz) << 32);
    };

    unordered_map<uint64_t, vector<int>> cells;
    for (int i=0; i<src.nv(); ++i)
        cells[cell_key(i)].push_back(i);

    // Build new vertex for each non-empty cell (centroid)
    vector<int> vmap(src.nv(), -1);
    Mesh dst;
    for (auto& kv : cells) {
        vector<int>& vlist = kv.second;
        double cx=0, cy=0, cz=0;
        for (int vi : vlist) {
            cx+=src.vx[vi]; cy+=src.vy[vi]; cz+=src.vz[vi];
        }
        double n = (double)vlist.size();
        cx/=n; cy/=n; cz/=n;
        int new_id = dst.nv();
        dst.vx.push_back(cx); dst.vy.push_back(cy); dst.vz.push_back(cz);
        for (int vi : vlist) vmap[vi] = new_id;
    }

    // Remap faces
    for (int i=0; i<src.nf(); ++i) {
        int a=vmap[src.fi[i]], b=vmap[src.fj[i]], c=vmap[src.fk[i]];
        if (a<0 || b<0 || c<0) continue;
        if (a==b || b==c || a==c) continue; // degenerate
        dst.fi.push_back(a); dst.fj.push_back(b); dst.fk.push_back(c);
    }

    return dst;
}

// ============================================================================
// QEM Edge Collapse
// ============================================================================

struct Quadric {
    double a,b,c,d, e,f,g, h,i, j;
    Quadric():a(0),b(0),c(0),d(0),e(0),f(0),g(0),h(0),i(0),j(0){}

    Quadric(double nx, double ny, double nz, double nd, double area) {
        double w = area * 0.5;
        a = w*nx*nx; b = w*nx*ny; c = w*nx*nz; d = w*nx*nd;
        e = w*ny*ny; f = w*ny*nz; g = w*ny*nd;
        h = w*nz*nz; i = w*nz*nd;
        j = w*nd*nd;
    }

    void add(double nx, double ny, double nz, double nd, double area) {
        double w = area * 0.5;
        a+=w*nx*nx; b+=w*nx*ny; c+=w*nx*nz; d+=w*nx*nd;
        e+=w*ny*ny; f+=w*ny*nz; g+=w*ny*nd;
        h+=w*nz*nz; i+=w*nz*nd;
        j+=w*nd*nd;
    }

    double eval(double x, double y, double z) const {
        return a*x*x + 2*b*x*y + 2*c*x*z + 2*d*x
             + e*y*y + 2*f*y*z + 2*g*y
             + h*z*z + 2*i*z + j;
    }
};

static Mesh qem_collapse(Mesh& src, int target_vertices) {
    int nv = src.nv(), nf = src.nf();
    if (nv <= target_vertices) return src;

    // Build adjacency: vertex->faces
    vector<vector<int>> vf(nv);
    for (int i=0; i<nf; ++i) {
        vf[src.fi[i]].push_back(i);
        vf[src.fj[i]].push_back(i);
        vf[src.fk[i]].push_back(i);
    }

    // Compute quadrics per vertex
    vector<Quadric> quadrics(nv);
    for (int i=0; i<nf; ++i) {
        int a=src.fi[i], b=src.fj[i], c=src.fk[i];
        // Face normal
        double abx=src.vx[b]-src.vx[a], aby=src.vy[b]-src.vy[a], abz=src.vz[b]-src.vz[a];
        double acx=src.vx[c]-src.vx[a], acy=src.vy[c]-src.vy[a], acz=src.vz[c]-src.vz[a];
        double nx=aby*acz-abz*acy, ny=abz*acx-abx*acz, nz=abx*acy-aby*acx;
        double area = sqrt(nx*nx+ny*ny+nz*nz);
        if (area < 1e-15) continue;
        nx/=area; ny/=area; nz/=area;
        double nd = -(nx*src.vx[a] + ny*src.vy[a] + nz*src.vz[a]);
        quadrics[a].add(nx,ny,nz,nd,area);
        quadrics[b].add(nx,ny,nz,nd,area);
        quadrics[c].add(nx,ny,nz,nd,area);
    }

    // Find edges and compute collapse costs
    struct Edge { int a,b; Edge(int x,int y):a(min(x,y)),b(max(x,y)){} };
    struct EdgeHash {
        size_t operator()(const Edge& e) const { return ((size_t)e.a<<32)|(size_t)e.b; }
    };
    struct EqEdge{ bool operator()(const Edge& x,const Edge& y) const {return x.a==y.a&&x.b==y.b;} };

    struct Collapse {
        double cost; int v0,v1; double tx,ty,tz;
        bool operator<(const Collapse& o) const { return cost > o.cost; }
    };

    vector<double> best_cost(nv, 1e100);
    vector<int> alive(nv, 1), rep(nv);
    for (int i=0; i<nv; ++i) rep[i]=i;

    auto find_rep = [&](int x) -> int {
        while (rep[x] != x) { rep[x] = rep[rep[x]]; x = rep[x]; }
        return x;
    };

    priority_queue<Collapse> heap;
    unordered_map<Edge, int, EdgeHash, EqEdge> edge_idx;

    for (int i=0; i<nf; ++i) {
        for (int k=0; k<3; ++k) {
            int a = (k==0)?src.fi[i]:(k==1)?src.fj[i]:src.fk[i];
            int b = (k==1)?src.fi[i]:(k==2)?src.fj[i]:src.fk[i];
            if (a > b) swap(a,b);
            Edge e(a,b);
            if (edge_idx.count(e)) continue;
            edge_idx[e] = 1;

            Quadric Q;
            Q.a=quadrics[a].a+quadrics[b].a; Q.b=quadrics[a].b+quadrics[b].b;
            Q.c=quadrics[a].c+quadrics[b].c; Q.d=quadrics[a].d+quadrics[b].d;
            Q.e=quadrics[a].e+quadrics[b].e; Q.f=quadrics[a].f+quadrics[b].f;
            Q.g=quadrics[a].g+quadrics[b].g; Q.h=quadrics[a].h+quadrics[b].h;
            Q.i=quadrics[a].i+quadrics[b].i; Q.j=quadrics[a].j+quadrics[b].j;

            // Find optimal position: solve 3x3 system
            // [a b c; b e f; c f h] * [x;y;z] = -[d;g;i]
            double A00=Q.a, A01=Q.b, A02=Q.c;
            double A10=Q.b, A11=Q.e, A12=Q.f;
            double A20=Q.c, A21=Q.f, A22=Q.h;
            double B0=-Q.d, B1=-Q.g, B2=-Q.i;

            // Cramer's rule
            double det = A00*(A11*A22-A12*A21) - A01*(A10*A22-A12*A20) + A02*(A10*A21-A11*A20);
            double tx,ty,tz, cost_val;

            if (fabs(det) > 1e-20) {
                double inv=1.0/det;
                tx = (B0*(A11*A22-A12*A21)-A01*(B1*A22-A12*B2)+A02*(B1*A21-A11*B2))*inv;
                ty = (A00*(B1*A22-A12*B2)-B0*(A10*A22-A12*A20)+A02*(A10*B2-B1*A20))*inv;
                tz = (A00*(A11*B2-B1*A21)-A01*(A10*B2-B1*A20)+B0*(A10*A21-A11*A20))*inv;
                cost_val = Q.eval(tx,ty,tz);
            } else {
                // Try midpoint and endpoints
                double mx=(src.vx[a]+src.vx[b])*0.5, my=(src.vy[a]+src.vy[b])*0.5, mz=(src.vz[a]+src.vz[b])*0.5;
                double cm=Q.eval(mx,my,mz);
                double ca=Q.eval(src.vx[a],src.vy[a],src.vz[a]);
                double cb=Q.eval(src.vx[b],src.vy[b],src.vz[b]);
                if (cm<=ca && cm<=cb) { tx=mx;ty=my;tz=mz; cost_val=cm; }
                else if (ca<=cb) { tx=src.vx[a];ty=src.vy[a];tz=src.vz[a]; cost_val=ca; }
                else { tx=src.vx[b];ty=src.vy[b];tz=src.vz[b]; cost_val=cb; }
            }
            if (cost_val < 0) cost_val = 0;

            Collapse col{cost_val,a,b,tx,ty,tz};
            if (cost_val < best_cost[a] || cost_val < best_cost[b]) {
                best_cost[a]=min(best_cost[a],cost_val);
                best_cost[b]=min(best_cost[b],cost_val);
                heap.push(col);
            }
        }
    }

    // Iterative collapse
    int current_v = nv;
    while (current_v > target_vertices && !heap.empty()) {
        Collapse c = heap.top(); heap.pop();
        int rv0=find_rep(c.v0), rv1=find_rep(c.v1);
        if (rv0==rv1 || !alive[rv0] || !alive[rv1]) continue;
        if (c.cost > best_cost[rv0] || c.cost > best_cost[rv1]) continue;
        if (rv0 > rv1) swap(rv0, rv1);

        // Simple manifold check: don't collapse if rv0 and rv1 share 3+ faces
        // (which would create a non-manifold edge)
        int common=0;
        for (int fi : vf[rv1]) {
            int a=src.fi[fi],b=src.fj[fi],c=src.fk[fi];
            if (a==rv0||b==rv0||c==rv0) common++;
        }
        if (common >= 3) continue;

        // Perform collapse
        src.vx[rv0]=c.tx; src.vy[rv0]=c.ty; src.vz[rv0]=c.tz;
        quadrics[rv0].a+=quadrics[rv1].a; quadrics[rv0].b+=quadrics[rv1].b;
        quadrics[rv0].c+=quadrics[rv1].c; quadrics[rv0].d+=quadrics[rv1].d;
        quadrics[rv0].e+=quadrics[rv1].e; quadrics[rv0].f+=quadrics[rv1].f;
        quadrics[rv0].g+=quadrics[rv1].g; quadrics[rv0].h+=quadrics[rv1].h;
        quadrics[rv0].i+=quadrics[rv1].i; quadrics[rv0].j+=quadrics[rv1].j;

        alive[rv1]=0; rep[rv1]=rv0;

        // Update faces: replace rv1 -> rv0
        for (int fi : vf[rv1]) {
            if (src.fi[fi]==rv1) src.fi[fi]=rv0;
            if (src.fj[fi]==rv1) src.fj[fi]=rv0;
            if (src.fk[fi]==rv1) src.fk[fi]=rv0;
            if (src.fi[fi]==src.fj[fi]||src.fj[fi]==src.fk[fi]||src.fi[fi]==src.fk[fi])
                continue; // degenerate - will be removed later
            bool found=false;
            for (int fj : vf[rv0]) if (fj==fi) {found=true; break;}
            if (!found) vf[rv0].push_back(fi);
        }
        vf[rv1].clear();

        // Update edges for rv0
        unordered_set<int> neighbors;
        for (int fi : vf[rv0]) {
            int a=src.fi[fi],b=src.fj[fi],c=src.fk[fi];
            for (int nb : {a,b,c}) if (nb!=rv0 && alive[nb]) neighbors.insert(nb);
        }
        for (int nb : neighbors) {
            Quadric Q;
            Q.a=quadrics[rv0].a+quadrics[nb].a; Q.b=quadrics[rv0].b+quadrics[nb].b;
            Q.c=quadrics[rv0].c+quadrics[nb].c; Q.d=quadrics[rv0].d+quadrics[nb].d;
            Q.e=quadrics[rv0].e+quadrics[nb].e; Q.f=quadrics[rv0].f+quadrics[nb].f;
            Q.g=quadrics[rv0].g+quadrics[nb].g; Q.h=quadrics[rv0].h+quadrics[nb].h;
            Q.i=quadrics[rv0].i+quadrics[nb].i; Q.j=quadrics[rv0].j+quadrics[nb].j;

            double A00=Q.a,A01=Q.b,A02=Q.c,A10=Q.b,A11=Q.e,A12=Q.f,A20=Q.c,A21=Q.f,A22=Q.h;
            double B0=-Q.d,B1=-Q.g,B2=-Q.i;
            double det=A00*(A11*A22-A12*A21)-A01*(A10*A22-A12*A20)+A02*(A10*A21-A11*A20);
            double tx,ty,tz,nc;

            if(fabs(det)>1e-20){
                double inv=1.0/det;
                tx=(B0*(A11*A22-A12*A21)-A01*(B1*A22-A12*B2)+A02*(B1*A21-A11*B2))*inv;
                ty=(A00*(B1*A22-A12*B2)-B0*(A10*A22-A12*A20)+A02*(A10*B2-B1*A20))*inv;
                tz=(A00*(A11*B2-B1*A21)-A01*(A10*B2-B1*A20)+B0*(A10*A21-A11*A20))*inv;
                nc=Q.eval(tx,ty,tz);
            }else{
                double mx=(src.vx[rv0]+src.vx[nb])*0.5,my=(src.vy[rv0]+src.vy[nb])*0.5,mz=(src.vz[rv0]+src.vz[nb])*0.5;
                nc=Q.eval(mx,my,mz);
                tx=mx;ty=my;tz=mz;
            }
            if(nc<0)nc=0;
            if(nc < best_cost[rv0] || nc < best_cost[nb]){
                best_cost[rv0]=min(best_cost[rv0],nc);
                best_cost[nb]=min(best_cost[nb],nc);
                heap.push(Collapse{nc,rv0,nb,tx,ty,tz});
            }
        }
        current_v--;
    }

    // Pack result: create rep->new_index map
    vector<int> rep_to_idx(nv, -1); // original rep -> new vertex index
    Mesh result;
    for(int i=0;i<nv;++i){
        int r=find_rep(i);
        if(alive[r] && rep_to_idx[r]<0){
            rep_to_idx[r] = result.nv();
            result.vx.push_back(src.vx[r]);
            result.vy.push_back(src.vy[r]);
            result.vz.push_back(src.vz[r]);
        }
    }

    // Collect valid faces
    for(int i=0;i<nf;++i){
        int a=src.fi[i],b=src.fj[i],c=src.fk[i];
        int ra=find_rep(a), rb=find_rep(b), rc=find_rep(c);
        int fa=rep_to_idx[ra], fb=rep_to_idx[rb], fc=rep_to_idx[rc];
        if(fa<0||fb<0||fc<0) continue;
        if(fa==fb||fb==fc||fa==fc) continue;
        result.fi.push_back(fa); result.fj.push_back(fb); result.fk.push_back(fc);
    }

    return result;
}

// ============================================================================
// Main simplification pipeline
// ============================================================================

static Mesh simplify(const Mesh& src, double target_ratio) {
    // target_ratio = fraction of original vertices to KEEP
    int nv = src.nv();
    int target = max(4, (int)(nv * target_ratio));

    // Large mesh → vertex clustering first to quickly reduce vertex count
    if (nv > 10000) {
        // Cluster to ~2x target for coarse simplification
        int cluster_res = max(4, (int)sqrt((double)target * 2));
        Mesh clustered = vertex_cluster(src, cluster_res);
        // Then QEM
        return qem_collapse(clustered, target);
    } else {
        return qem_collapse(const_cast<Mesh&>(src), target);
    }
}

int main(int argc, char** argv) {
    Mesh src = load_obj();

    double target_ratio = 0.1; // keep 10% = 90% compression
    if (argc > 1) {
        target_ratio = atof(argv[1]);
        if (target_ratio < 0.001) target_ratio = 0.001;
        if (target_ratio > 1.0) target_ratio = 1.0;
    }

    Mesh result = simplify(src, target_ratio);
    save_obj(result);
    return 0;
}
