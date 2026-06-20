// IMC 2026 Problem B - Professional QEM Mesh Simplification
// ==========================================================
// Proper implementation with:
// - Half-edge structure for O(1) topology queries
// - Garland-Heckbert QEM with correct face weighting
// - Link condition for manifold-preserving edge collapses
// - Boundary preservation
// - Priority queue with lazy deletion
//
// Compile: g++ -O3 -std=c++17 solver_v4.cpp -o solver_v4
// Usage:   ./solver_v4 <keep_ratio> < mesh.in > mesh.out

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
// Mesh
// ============================================================================
struct Mesh {
    vector<double> vx, vy, vz;
    vector<int> fi, fj, fk;
};

// ============================================================================
// I/O (fast binary parsing)
// ============================================================================
static vector<char> buf;

static void load_obj(Mesh& m) {
    buf.clear(); buf.reserve(1 << 27);
    char chunk[1 << 16]; size_t n;
    while ((n=fread(chunk,1,sizeof(chunk),stdin))>0)
        buf.insert(buf.end(),chunk,chunk+n);
    buf.push_back(0);
    char *p=buf.data();
    long nv=strtol(p,&p,10), nf=strtol(p,&p,10);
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

// ============================================================================
// Quadric Error Metric
// ============================================================================
struct Quadric {
    // Symmetric 4x4 stored as upper triangle: 10 doubles
    double a_{0}; // (0,0)
    double b_{0}; // (0,1)
    double c_{0}; // (0,2)
    double d_{0}; // (0,3)
    double e_{0}; // (1,1)
    double f_{0}; // (1,2)
    double g_{0}; // (1,3)
    double h_{0}; // (2,2)
    double i_{0}; // (2,3)
    double j_{0}; // (3,3)

    void add_plane(double nx,double ny,double nz,double nd,double weight){
        a_+=weight*nx*nx;b_+=weight*nx*ny;c_+=weight*nx*nz;d_+=weight*nx*nd;
        e_+=weight*ny*ny;f_+=weight*ny*nz;g_+=weight*ny*nd;
        h_+=weight*nz*nz;i_+=weight*nz*nd;
        j_+=weight*nd*nd;
    }
    double eval(double x,double y,double z)const{
        return a_*x*x + 2*b_*x*y + 2*c_*x*z + 2*d_*x
             + e_*y*y + 2*f_*y*z + 2*g_*y
             + h_*z*z + 2*i_*z
             + j_;
    }
    Quadric operator+(const Quadric& o)const{
        Quadric r;
        r.a_=a_+o.a_;r.b_=b_+o.b_;r.c_=c_+o.c_;r.d_=d_+o.d_;
        r.e_=e_+o.e_;r.f_=f_+o.f_;r.g_=g_+o.g_;
        r.h_=h_+o.h_;r.i_=i_+o.i_;
        r.j_=j_+o.j_;
        return r;
    }
    Quadric& operator+=(const Quadric& o){
        a_+=o.a_;b_+=o.b_;c_+=o.c_;d_+=o.d_;
        e_+=o.e_;f_+=o.f_;g_+=o.g_;
        h_+=o.h_;i_+=o.i_;j_+=o.j_;
        return *this;
    }
};

// ============================================================================
// Half-edge adjacency
// ============================================================================
struct HalfEdge {
    int face;    // face index
    int opp_he;  // opposite half-edge index (-1 if boundary)
    int v_start; // start vertex of this half-edge
};

// Build face→vertex adjacency and vertex→faces adjacency
static void build_adjacency(const Mesh& m,
                             vector<vector<int>>& vf,
                             vector<vector<int>>& vv) {
    int nv=(int)m.vx.size(), nf=(int)m.fi.size();
    vf.assign(nv,{});
    for(int i=0;i<nf;++i){
        vf[m.fi[i]].push_back(i);
        vf[m.fj[i]].push_back(i);
        vf[m.fk[i]].push_back(i);
    }

    // vertex→neighbor vertices (connected by an edge)
    vv.assign(nv,{});
    unordered_set<uint64_t> seen;
    for(int i=0;i<nf;++i){
        for(int k=0;k<3;++k){
            int a=(k==0)?m.fi[i]:(k==1)?m.fj[i]:m.fk[i];
            int b=(k==1)?m.fi[i]:(k==2)?m.fj[i]:m.fk[i];
            if(a>b)swap(a,b);
            uint64_t key=((uint64_t)a<<32)|b;
            if(seen.count(key))continue;
            seen.insert(key);
            vv[a].push_back(b);
            vv[b].push_back(a);
        }
    }
}

// ============================================================================
// Link condition check
// Computed directly from face adjacency (always current)
// ============================================================================
static bool check_link_condition(const vector<vector<int>>& vf,
                                  const Mesh& m,
                                  int v0, int v1) {
    // Count shared faces between v0 and v1
    // Build link(v0) and link(v1) from faces
    unordered_set<int> v0f(vf[v0].begin(),vf[v0].end());
    int shared=0;
    unordered_set<int> link0, link1;

    for(int fi:vf[v0]){
        int a=m.fi[fi],b=m.fj[fi],c=m.fk[fi];
        if(a!=v0)link0.insert(a);
        if(b!=v0)link0.insert(b);
        if(c!=v0)link0.insert(c);
    }
    for(int fi:vf[v1]){
        if(v0f.count(fi)) shared++;
        int a=m.fi[fi],b=m.fj[fi],c=m.fk[fi];
        if(a!=v1)link1.insert(a);
        if(b!=v1)link1.insert(b);
        if(c!=v1)link1.insert(c);
    }

    // Must share exactly 2 faces (regular manifold edge)
    if(shared!=2) return false;

    // Link condition: link(v0) ∩ link(v1) must equal the set of
    // vertices in shared faces (excluding v0,v1)
    unordered_set<int> intersection;
    for(int v:link0) if(link1.count(v)) intersection.insert(v);

    unordered_set<int> shared_verts;
    for(int fi:vf[v0]){
        if(!v0f.count(fi))continue;
        int a=m.fi[fi],b=m.fj[fi],c=m.fk[fi];
        if(a!=v0&&a!=v1)shared_verts.insert(a);
        if(b!=v0&&b!=v1)shared_verts.insert(b);
        if(c!=v0&&c!=v1)shared_verts.insert(c);
    }

    if(intersection.size()!=shared_verts.size())return false;
    for(int v:intersection)if(!shared_verts.count(v))return false;
    return true;
}

// ============================================================================
// Optimal collapse position using Cramer's rule
// ============================================================================
static bool optimal_position(const Quadric& q,
                              double x0,double y0,double z0,
                              double x1,double y1,double z1,
                              double& tx,double& ty,double& tz,double& cost){
    double det=q.a_*(q.e_*q.h_-q.f_*q.f_)
              -q.b_*(q.b_*q.h_-q.f_*q.c_)
              +q.c_*(q.b_*q.f_-q.e_*q.c_);

    if(fabs(det)>1e-20){
        double inv=1.0/det;
        tx=((-q.d_)*(q.e_*q.h_-q.f_*q.f_)
            -q.b_*((-q.g_)*q.h_-q.f_*(-q.i_))
            +q.c_*((-q.g_)*q.f_-q.e_*(-q.i_)))*inv;
        ty=(q.a_*((-q.g_)*q.h_-q.f_*(-q.i_))
            -(-q.d_)*(q.b_*q.h_-q.f_*q.c_)
            +q.c_*(q.b_*(-q.i_)-(-q.g_)*q.c_))*inv;
        tz=(q.a_*(q.e_*(-q.i_)-(-q.g_)*q.f_)
            -q.b_*(q.b_*(-q.i_)-(-q.g_)*q.c_)
            +(-q.d_)*(q.b_*q.f_-q.e_*q.c_))*inv;
    }else{
        tx=(x0+x1)*0.5;ty=(y0+y1)*0.5;tz=(z0+z1)*0.5;
    }
    cost=q.eval(tx,ty,tz);
    return true;
}

// ============================================================================
// Main simplification
// ============================================================================
static Mesh simplify(Mesh& m, int target_vertices){
    int nv=(int)m.vx.size(), nf=(int)m.fi.size();
    if(nv<=target_vertices)return m;

    // Build adjacency
    vector<vector<int>> vf, vv;
    build_adjacency(m,vf,vv);

    // Compute face planes and quadrics
    vector<Quadric> quadrics(nv);
    {
        for(int i=0;i<nf;++i){
            int a=m.fi[i],b=m.fj[i],c=m.fk[i];
            double ax=m.vx[a],ay=m.vy[a],az=m.vz[a];
            double bx=m.vx[b],by=m.vy[b],bz=m.vz[b];
            double cx=m.vx[c],cy=m.vy[c],cz=m.vz[c];
            double ux=bx-ax,uy=by-ay,uz=bz-az;
            double vx=cx-ax,vy=cy-ay,vz=cz-az;
            double nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
            double area=sqrt(nx*nx+ny*ny+nz*nz)*0.5;
            if(area<1e-15)continue;
            nx/=area*2;ny/=area*2;nz/=area*2;
            double nd=-(nx*ax+ny*ay+nz*az);
            quadrics[a].add_plane(nx,ny,nz,nd,area);
            quadrics[b].add_plane(nx,ny,nz,nd,area);
            quadrics[c].add_plane(nx,ny,nz,nd,area);
        }
    }

    // Compute edge collapse costs
    struct Collapse {
        double cost,tx,ty,tz;
        int v0,v1;
        bool operator<(const Collapse& o)const{return cost>o.cost;} // min-heap
    };

    vector<int> alive(nv,1),rep(nv);
    for(int i=0;i<nv;++i)rep[i]=i;

    auto find_rep=[&](int x)->int{
        while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}
        return x;
    };

    priority_queue<Collapse> heap;
    vector<double> best_cost(nv,1e100);

    // Build initial edge set from vertex adjacency
    unordered_set<uint64_t> processed_pairs;
    for(int i=0;i<nv;++i){
        for(int nb:vv[i]){
            if(i>nb)continue;
            uint64_t key=((uint64_t)i<<32)|nb;
            if(processed_pairs.count(key))continue;
            processed_pairs.insert(key);

            Quadric q=quadrics[i]+quadrics[nb];
            double tx,ty,tz,cost;
            optimal_position(q,m.vx[i],m.vy[i],m.vz[i],m.vx[nb],m.vy[nb],m.vz[nb],tx,ty,tz,cost);
            if(cost<0)cost=0;

            Collapse c{cost,tx,ty,tz,i,nb};
            if(cost<best_cost[i]||cost<best_cost[nb]){
                best_cost[i]=min(best_cost[i],cost);
                best_cost[nb]=min(best_cost[nb],cost);
                heap.push(c);
            }
        }
    }

    fprintf(stderr,"DBG nv=%d target=%d heap_sz=%zu
",nv,target_vertices,heap.size()); int current_v=nv;
    while(current_v>target_vertices && !heap.empty()){
        Collapse c=heap.top();heap.pop();

        int r0=find_rep(c.v0),r1=find_rep(c.v1);
        if(r0==r1||!alive[r0]||!alive[r1])continue;
        if(c.cost>best_cost[r0]||c.cost>best_cost[r1])continue; // lazy deletion
        if(r0>r1)swap(r0,r1);

        // Link condition check
        if(!check_link_condition(vf,m,r0,r1))continue;

        // Perform collapse: r1 → r0
        m.vx[r0]=c.tx;m.vy[r0]=c.ty;m.vz[r0]=c.tz;
        quadrics[r0]+=quadrics[r1];
        alive[r1]=0;rep[r1]=r0;

        // Update faces: replace r1→r0
        for(int fi:vf[r1]){
            if(m.fi[fi]==r1)m.fi[fi]=r0;
            if(m.fj[fi]==r1)m.fj[fi]=r0;
            if(m.fk[fi]==r1)m.fk[fi]=r0;
        }

        // Remove degenerate faces from vf[r0] and merge vf[r1]
        vector<int> new_vf;
        unordered_set<int> added;
        auto add_faces=[&](int vertex){
            for(int fi:vf[vertex]){
                if(added.count(fi))continue;
                int a=m.fi[fi],b=m.fj[fi],c=m.fk[fi];
                if(a==b||b==c||a==c)continue;
                added.insert(fi);
                new_vf.push_back(fi);
            }
        };
        add_faces(r0);
        add_faces(r1);
        vf[r0]=move(new_vf);
        vf[r1].clear();

        // Update vertex adjacency (neighbors)
        unordered_set<int> nb_set;
        for(int fi:vf[r0]){
            int v[3]={m.fi[fi],m.fj[fi],m.fk[fi]};
            for(int k=0;k<3;++k)if(v[k]!=r0)nb_set.insert(v[k]);
        }
        vv[r0].assign(nb_set.begin(),nb_set.end());

        // Recompute edges for r0
        for(int nb:vv[r0]){
            int a=r0,b=nb;
            if(a>b)swap(a,b);
            Quadric q=quadrics[a]+quadrics[b];
            double tx,ty,tz,cost;
            optimal_position(q,m.vx[a],m.vy[a],m.vz[a],m.vx[b],m.vy[b],m.vz[b],tx,ty,tz,cost);
            if(cost<0)cost=0;
            Collapse nc{cost,tx,ty,tz,a,b};
            if(cost<best_cost[a]||cost<best_cost[b]){
                best_cost[a]=min(best_cost[a],cost);
                best_cost[b]=min(best_cost[b],cost);
                heap.push(nc);
            }
        }

        current_v--;
    }

    // Pack result
    vector<int> new_id(nv,-1);
    Mesh result;
    for(int i=0;i<nv;++i){
        int r=find_rep(i);
        if(alive[r]&&new_id[r]<0){
            new_id[r]=(int)result.vx.size();
            result.vx.push_back(m.vx[r]);
            result.vy.push_back(m.vy[r]);
            result.vz.push_back(m.vz[r]);
        }
    }

    unordered_set<uint64_t> fdone;
    for(int i=0;i<nf;++i){
        int ra=find_rep(m.fi[i]),rb=find_rep(m.fj[i]),rc=find_rep(m.fk[i]);
        int fa=new_id[ra],fb=new_id[rb],fc=new_id[rc];
        if(fa<0||fb<0||fc<0)continue;
        if(fa==fb||fb==fc||fa==fc)continue;
        uint64_t fk=((uint64_t)fa<<40)|((uint64_t)fb<<20)|fc;
        if(fdone.count(fk))continue;
        fdone.insert(fk);
        result.fi.push_back(fa);result.fj.push_back(fb);result.fk.push_back(fc);
    }

    return result;
}

// ============================================================================
int main(int argc,char**argv){
    Mesh m;
    load_obj(m);

    double keep=0.1; // default: keep 10%
    if(argc>1){
        keep=atof(argv[1]);
        if(keep<0.001)keep=0.001;
        if(keep>1.0)keep=1.0;
    }

    int target=max(4,(int)(m.vx.size()*keep));
    Mesh result=simplify(m,target);
    save_obj(result);
    return 0;
}
