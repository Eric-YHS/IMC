// IMC 2026 v319 - 0621v2: analyzer + conservative plane-patch reconstruction.
//
// This wraps the proven v278 solver.  Its output is used as the permanent
// fallback; this file only removes an independent set of vertices from
// high-confidence planar patch interiors, then retriangulates each simple
// cavity in the original patch plane.
#define main v278_baseline_main
#include "qem_v278.cpp"
#undef main

#include <array>
#ifdef _WIN32
#include <io.h>
#define PP_FILENO _fileno
#define PP_DUP _dup
#define PP_DUP2 _dup2
#define PP_CLOSE _close
#else
#include <unistd.h>
#define PP_FILENO fileno
#define PP_DUP dup
#define PP_DUP2 dup2
#define PP_CLOSE close
#endif

struct PPFace { int a,b,c; };
struct PPMesh { vector<V3> p; vector<PPFace> f; };
struct PPEdge {
    int a=-1,b=-1, n=0;
    int face[3]={-1,-1,-1};
};
struct PPPatch {
    vector<int> faces;
    V3 n{0,0,0}, origin{0,0,0};
    float area=0;
};
struct PPRejects {
    int boundary=0, ring=0, silhouette=0, topology=0, slab=0, conflict=0;
};

static inline V3 pp_normalize(V3 a) {
    float l=len(a); return l>1e-20f ? a*(1.0f/l) : V3{0,0,0};
}
static inline uint64_t pp_edge_key(int a,int b) {
    if(a>b) swap(a,b);
    return ((uint64_t)(uint32_t)a<<32) | (uint32_t)b;
}
static inline void pp_skip(char*&p) { while(*p && *p<=' ') ++p; }

static bool pp_read_mesh(FILE* in, PPMesh& m) {
    if(fseek(in,0,SEEK_END)!=0) return false;
    long n=ftell(in); if(n<=0 || fseek(in,0,SEEK_SET)!=0) return false;
    string text((size_t)n,'\0');
    if(fread(&text[0],1,(size_t)n,in)!=(size_t)n) return false;
    text.push_back('\0'); char* q=&text[0];
    int nv=(int)strtol(q,&q,10), nf=(int)strtol(q,&q,10);
    if(nv<4 || nf<4 || nv>20000000 || nf>40000000) return false;
    m.p.resize(nv); m.f.resize(nf);
    for(int i=0;i<nv;i++) {
        pp_skip(q); if(*q!='v') return false; ++q;
        m.p[i].x=(float)strtod(q,&q); m.p[i].y=(float)strtod(q,&q); m.p[i].z=(float)strtod(q,&q);
    }
    for(int i=0;i<nf;i++) {
        pp_skip(q); if(*q!='f') return false; ++q;
        m.f[i].a=(int)strtol(q,&q,10)-1; m.f[i].b=(int)strtol(q,&q,10)-1; m.f[i].c=(int)strtol(q,&q,10)-1;
        if(m.f[i].a<0 || m.f[i].b<0 || m.f[i].c<0 || m.f[i].a>=nv || m.f[i].b>=nv || m.f[i].c>=nv) return false;
    }
    return true;
}

static void pp_copy(FILE* in) {
    rewind(in); char chunk[1<<16]; size_t n;
    while((n=fread(chunk,1,sizeof(chunk),in))>0) fwrite(chunk,1,n,stdout);
}

static void pp_write(const PPMesh& m) {
    string out; out.reserve(m.p.size()*40+m.f.size()*24+32); char line[96];
    int n=snprintf(line,sizeof(line),"%d %d\n",(int)m.p.size(),(int)m.f.size()); out.append(line,n);
    for(const V3& v:m.p) { n=snprintf(line,sizeof(line),"v %.10g %.10g %.10g\n",v.x,v.y,v.z); out.append(line,n); }
    for(const PPFace& t:m.f) { n=snprintf(line,sizeof(line),"f %d %d %d\n",t.a+1,t.b+1,t.c+1); out.append(line,n); }
    fwrite(out.data(),1,out.size(),stdout);
}

static void pp_compact(PPMesh& m) {
    vector<char> used(m.p.size(),0); vector<PPFace> faces; faces.reserve(m.f.size());
    for(const PPFace& t:m.f) {
        if(t.a<0 || t.b<0 || t.c<0 || t.a==t.b || t.b==t.c || t.a==t.c) continue;
        V3 n=cross(m.p[t.b]-m.p[t.a],m.p[t.c]-m.p[t.a]);
        if(len2(n)<1e-24f) continue;
        faces.push_back(t); used[t.a]=used[t.b]=used[t.c]=1;
    }
    vector<int> remap(m.p.size(),-1); vector<V3> p; p.reserve(m.p.size());
    for(size_t i=0;i<m.p.size();i++) if(used[i]) { remap[i]=(int)p.size(); p.push_back(m.p[i]); }
    for(PPFace& t:faces) { t.a=remap[t.a]; t.b=remap[t.b]; t.c=remap[t.c]; }
    m.p.swap(p); m.f.swap(faces);
}

struct PP2 { double x,y; };
static inline double pp_cross2(PP2 a,PP2 b,PP2 c) {
    return (b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x);
}
static inline int pp_sign(double x) { return x>1e-12 ? 1 : (x<-1e-12 ? -1 : 0); }
static bool pp_segments_cross(PP2 a,PP2 b,PP2 c,PP2 d) {
    int a1=pp_sign(pp_cross2(a,b,c)), a2=pp_sign(pp_cross2(a,b,d));
    int b1=pp_sign(pp_cross2(c,d,a)), b2=pp_sign(pp_cross2(c,d,b));
    return a1*a2<=0 && b1*b2<=0;
}
static bool pp_inside_or_edge(PP2 p,PP2 a,PP2 b,PP2 c,int orient) {
    return pp_cross2(a,b,p)*orient>=-1e-12 && pp_cross2(b,c,p)*orient>=-1e-12 && pp_cross2(c,a,p)*orient>=-1e-12;
}

// 0=accepted, 1=topology/cavity rejection, 2=plane-slab rejection.
static int pp_make_cavity(const PPMesh& m, int v, const vector<vector<int>>& vf,
                          const PPPatch& patch, const vector<int>& pid, float slab,
                          vector<PPFace>& created) {
    unordered_map<int,vector<int>> ring_adj;
    for(int fid:vf[v]) {
        if(fid<0 || fid>=(int)m.f.size()) return 1;
        const PPFace& t=m.f[fid];
        int a=-1,b=-1;
        if(t.a==v) { a=t.b; b=t.c; }
        else if(t.b==v) { a=t.c; b=t.a; }
        else if(t.c==v) { a=t.a; b=t.b; }
        else continue;
        if(a<0 || b<0 || pid[fid]<0) return 1;
        ring_adj[a].push_back(b); ring_adj[b].push_back(a);
    }
    if(ring_adj.size()<3) return 1;
    for(const auto& kv:ring_adj) if(kv.second.size()!=2) return 1;
    vector<int> ring; ring.reserve(ring_adj.size());
    int start=ring_adj.begin()->first, prev=-1, cur=start;
    do {
        ring.push_back(cur);
        const vector<int>& n=ring_adj[cur]; int next=(n[0]==prev ? n[1] : n[0]);
        prev=cur; cur=next;
        if(ring.size()>ring_adj.size()) return 1;
    } while(cur!=start);
    if(ring.size()!=ring_adj.size()) return 1;

    V3 axis=fabsf(patch.n.x)<0.8f ? V3{1,0,0} : V3{0,1,0};
    V3 u=pp_normalize(cross(axis,patch.n)), w=cross(patch.n,u);
    vector<PP2> q(ring.size());
    for(size_t i=0;i<ring.size();i++) {
        V3 d=m.p[ring[i]]-patch.origin;
        if(fabsf(dot(d,patch.n))>slab) return 2;
        q[i]={dot(d,u),dot(d,w)};
    }
    double twice_area=0;
    for(size_t i=0;i<q.size();i++) twice_area+=q[i].x*q[(i+1)%q.size()].y-q[i].y*q[(i+1)%q.size()].x;
    if(fabs(twice_area)<1e-16) return 1;
    for(size_t i=0;i<q.size();i++) for(size_t j=i+1;j<q.size();j++) {
        size_t i2=(i+1)%q.size(), j2=(j+1)%q.size();
        if(i==j || i2==j || j2==i || (i==0 && j2==0)) continue;
        if(pp_segments_cross(q[i],q[i2],q[j],q[j2])) return 1;
    }
    int orient=twice_area>0 ? 1 : -1;
    vector<int> rem(ring.size()); for(size_t i=0;i<rem.size();i++) rem[i]=(int)i;
    vector<PPFace> tmp; tmp.reserve(ring.size()-2);
    while(rem.size()>3) {
        bool cut=false;
        for(size_t k=0;k<rem.size();k++) {
            int ia=rem[(k+rem.size()-1)%rem.size()], ib=rem[k], ic=rem[(k+1)%rem.size()];
            if(pp_cross2(q[ia],q[ib],q[ic])*orient<=1e-12) continue;
            bool contains=false;
            for(int id:rem) if(id!=ia && id!=ib && id!=ic && pp_inside_or_edge(q[id],q[ia],q[ib],q[ic],orient)) { contains=true; break; }
            if(contains) continue;
            tmp.push_back({ring[ia],ring[ib],ring[ic]}); rem.erase(rem.begin()+k); cut=true; break;
        }
        if(!cut) return 1;
    }
    tmp.push_back({ring[rem[0]],ring[rem[1]],ring[rem[2]]});
    for(PPFace& t:tmp) {
        V3 n=cross(m.p[t.b]-m.p[t.a],m.p[t.c]-m.p[t.a]);
        if(len2(n)<1e-24f) return 1;
        if(dot(n,patch.n)<0) swap(t.b,t.c);
        if(dot(pp_normalize(cross(m.p[t.b]-m.p[t.a],m.p[t.c]-m.p[t.a])),patch.n)<0.9992f) return 1;
    }
    created.swap(tmp); return 0;
}

static float pp_thin_shell_proxy(const PPMesh& m,const vector<V3>& vn,float diag,V3 mn) {
    int n=(int)m.p.size(), stride=max(1,n/20000); vector<int> sample;
    for(int i=0;i<n;i+=stride) sample.push_back(i);
    if(sample.size()<2 || diag<1e-12f) return 0;
    float cell=0.02f*diag, near2=0.000144f*diag*diag;
    unordered_map<uint64_t,vector<int>,KH> grid;
    auto key=[&](const V3& p) {
        uint64_t x=(uint64_t)max(0,min(65535,(int)floorf((p.x-mn.x)/cell)));
        uint64_t y=(uint64_t)max(0,min(65535,(int)floorf((p.y-mn.y)/cell)));
        uint64_t z=(uint64_t)max(0,min(65535,(int)floorf((p.z-mn.z)/cell)));
        return x|(y<<16)|(z<<32);
    };
    for(int i:sample) grid[key(m.p[i])].push_back(i);
    int near_opp=0;
    for(int i:sample) {
        int cx=(int)floorf((m.p[i].x-mn.x)/cell), cy=(int)floorf((m.p[i].y-mn.y)/cell), cz=(int)floorf((m.p[i].z-mn.z)/cell); bool hit=false;
        for(int dx=-1;dx<=1 && !hit;dx++) for(int dy=-1;dy<=1 && !hit;dy++) for(int dz=-1;dz<=1 && !hit;dz++) {
            int x=cx+dx,y=cy+dy,z=cz+dz; if(x<0||y<0||z<0) continue;
            uint64_t k=(uint64_t)x|((uint64_t)y<<16)|((uint64_t)z<<32); auto it=grid.find(k); if(it==grid.end()) continue;
            for(int j:it->second) if(j!=i && len2(m.p[i]-m.p[j])<near2 && dot(vn[i],vn[j])<-0.8f) { hit=true; break; }
        }
        if(hit) near_opp++;
    }
    return (float)near_opp/(float)sample.size();
}

static int pp_analyze_and_reconstruct(PPMesh& m) {
    const int nv=(int)m.p.size(), nf=(int)m.f.size(); if(nv<4 || nf<4) return 0;
    V3 mn=m.p[0],mx=m.p[0];
    for(const V3& p:m.p) { mn.x=min(mn.x,p.x); mn.y=min(mn.y,p.y); mn.z=min(mn.z,p.z); mx.x=max(mx.x,p.x); mx.y=max(mx.y,p.y); mx.z=max(mx.z,p.z); }
    float diag=len(mx-mn); if(diag<1e-12f) return 0;
    vector<V3> fn(nf,{0,0,0}), fc(nf,{0,0,0}), vn(nv,{0,0,0}); vector<float> fa(nf,0);
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++) {
        const PPFace& t=m.f[i]; V3 a=m.p[t.a],b=m.p[t.b],c=m.p[t.c]; V3 raw=cross(b-a,c-a); float l=len(raw);
        if(l<1e-20f) continue;
        fn[i]=raw*(1.0f/l); fa[i]=0.5f*l; fc[i]=(a+b+c)*(1.0f/3.0f);
        for(int v:{t.a,t.b,t.c}) { vf[v].push_back(i); vn[v]=vn[v]+raw; }
    }
    for(V3& n:vn) n=pp_normalize(n);
    unordered_map<uint64_t,PPEdge,KH> edges; edges.reserve((size_t)nf*2);
    auto add_edge=[&](int a,int b,int fid) {
        uint64_t k=pp_edge_key(a,b); auto it=edges.find(k);
        if(it==edges.end()) { PPEdge e; e.a=min(a,b); e.b=max(a,b); e.face[e.n++]=fid; edges.emplace(k,e); }
        else if(it->second.n<3) it->second.face[it->second.n++]=fid;
        else it->second.n++;
    };
    for(int i=0;i<nf;i++) { const PPFace&t=m.f[i]; add_edge(t.a,t.b,i); add_edge(t.b,t.c,i); add_edge(t.c,t.a,i); }
    vector<float> lengths; lengths.reserve(edges.size()); vector<vector<int>> fadj(nf), nbr(nv); vector<char> boundary(nv,0), risk(nv,0);
    vector<array<int,2>> crease_nbr(nv); for(auto& a:crease_nbr) a={{-1,-1}}; vector<int> crease_deg(nv,0);
    int manifold_edges=0, crease_edges=0;
    const float crease_dot=cosf(20.0f*3.1415926535f/180.0f);
    for(const auto& kv:edges) {
        const PPEdge& e=kv.second; lengths.push_back(len(m.p[e.a]-m.p[e.b])); nbr[e.a].push_back(e.b); nbr[e.b].push_back(e.a);
        if(e.n!=2) { boundary[e.a]=boundary[e.b]=1; continue; }
        int f0=e.face[0],f1=e.face[1]; if(fa[f0]<=0 || fa[f1]<=0) continue;
        manifold_edges++; fadj[f0].push_back(f1); fadj[f1].push_back(f0);
        float nd=dot(fn[f0],fn[f1]);
        if(nd<crease_dot) { crease_edges++; if(crease_deg[e.a]<2) crease_nbr[e.a][crease_deg[e.a]]=e.b; if(crease_deg[e.b]<2) crease_nbr[e.b][crease_deg[e.b]]=e.a; crease_deg[e.a]++; crease_deg[e.b]++; }
        for(int ax=0;ax<3;ax++) if((&fn[f0].x)[ax]*(&fn[f1].x)[ax] < -1e-6f) { risk[e.a]=risk[e.b]=1; break; }
    }
    if(lengths.empty()) return 0;
    nth_element(lengths.begin(),lengths.begin()+lengths.size()/2,lengths.end());
    float median_edge=max(1e-12f,lengths[lengths.size()/2]);
    const float plane_tol=max(1e-8f,min(5e-5f*diag,0.15f*median_edge));
    const float patch_dot=0.9992f;

    vector<int> pid(nf,-1); vector<PPPatch> patches;
    for(int seed=0;seed<nf;seed++) if(fa[seed]>0 && pid[seed]<0) {
        int id=(int)patches.size(); patches.push_back(PPPatch()); PPPatch& p=patches.back();
        V3 sum_n=fn[seed]*fa[seed], sum_c=fc[seed]*fa[seed]; float sum_a=fa[seed];
        p.n=fn[seed]; p.origin=fc[seed]; vector<int> todo(1,seed); pid[seed]=id;
        while(!todo.empty()) {
            int f=todo.back(); todo.pop_back(); p.faces.push_back(f); p.area+=fa[f];
            for(int g:fadj[f]) if(pid[g]<0 && fa[g]>0) {
                V3 cur_n=pp_normalize(sum_n), cur_o=sum_c*(1.0f/sum_a); const PPFace& t=m.f[g];
                float r=max(fabsf(dot(m.p[t.a]-cur_o,cur_n)),max(fabsf(dot(m.p[t.b]-cur_o,cur_n)),fabsf(dot(m.p[t.c]-cur_o,cur_n))));
                if(dot(fn[g],cur_n)<patch_dot || r>plane_tol) continue;
                pid[g]=id; todo.push_back(g); sum_n=sum_n+fn[g]*fa[g]; sum_c=sum_c+fc[g]*fa[g]; sum_a+=fa[g];
            }
        }
        p.n=pp_normalize(sum_n); p.origin=sum_c*(1.0f/sum_a);
    }

    vector<int> vpid(nv,-1); vector<char> multi(nv,0);
    for(int f=0;f<nf;f++) if(pid[f]>=0) for(int v:{m.f[f].a,m.f[f].b,m.f[f].c}) {
        if(vpid[v]<0) vpid[v]=pid[f]; else if(vpid[v]!=pid[f]) multi[v]=1;
    }
    int planar_faces=0, largest_faces=0, raw_interior=0, risk_vertices=0, straight_crease=0;
    float total_area=0, largest_area=0;
    for(float a:fa) total_area+=a;
    for(const PPPatch& p:patches) if((int)p.faces.size()>=64) { planar_faces+=(int)p.faces.size(); largest_faces=max(largest_faces,(int)p.faces.size()); largest_area=max(largest_area,p.area); }
    vector<char> interior(nv,0);
    for(int v=0;v<nv;v++) if(vpid[v]>=0 && !multi[v] && !boundary[v] && (int)patches[vpid[v]].faces.size()>=64) { interior[v]=1; raw_interior++; }
    for(int v=0;v<nv;v++) if(risk[v]) risk_vertices++;
    for(int v=0;v<nv;v++) if(crease_deg[v]==2) {
        int a=crease_nbr[v][0],b=crease_nbr[v][1]; V3 da=pp_normalize(m.p[a]-m.p[v]), db=pp_normalize(m.p[b]-m.p[v]);
        if(fabsf(dot(da,db))>=cosf(3.0f*3.1415926535f/180.0f)) straight_crease++;
    }
    float thin=pp_thin_shell_proxy(m,vn,diag,mn);
    float planar_ratio=nf ? (float)planar_faces/nf : 0, largest_ratio=nf ? (float)largest_faces/nf : 0;
    float interior_ratio=nv ? (float)raw_interior/nv : 0, risk_ratio=nv ? (float)risk_vertices/nv : 0;
    float crease_ratio=manifold_edges ? (float)crease_edges/manifold_edges : 0, straight_ratio=nv ? (float)straight_crease/nv : 0;
    fprintf(stderr,"v319 analyzer: planar_face_ratio=%.4f largest_planar_patch_ratio=%.4f largest_area_ratio=%.4f planar_interior_vertex_ratio=%.4f crease_edge_ratio=%.4f straight_crease_vertex_ratio=%.4f silhouette_risk_ratio=%.4f thin_shell_proxy=%.4f facetedness_score=%.4f\n",planar_ratio,largest_ratio,total_area>0?largest_area/total_area:0,interior_ratio,crease_ratio,straight_ratio,risk_ratio,thin,crease_ratio);

    bool patch_mode=largest_ratio>=0.22f && interior_ratio>=0.01f && risk_ratio<=0.12f && thin<0.15f;
    fprintf(stderr,"v319 chooser: selected_%s (largest=%.4f interior=%.4f silhouette=%.4f thin=%.4f)\n",patch_mode?"patch_mode":"v278_safe",largest_ratio,interior_ratio,risk_ratio,thin);
    if(!patch_mode) return 0;

    PPRejects rej; vector<int> candidates; candidates.reserve(raw_interior);
    for(int v=0;v<nv;v++) if(interior[v]) {
        if(risk[v]) { rej.silhouette++; continue; }
        bool safe_ring=true; for(int u:nbr[v]) if(!interior[u] || vpid[u]!=vpid[v]) { safe_ring=false; break; }
        if(!safe_ring) { rej.ring++; continue; }
        candidates.push_back(v);
    }
    sort(candidates.begin(),candidates.end()); vector<char> blocked(nv,0); vector<int> removed; vector<PPFace> additions;
    for(int v:candidates) {
        if(blocked[v]) { rej.conflict++; continue; }
        vector<PPFace> cavity; int rc=pp_make_cavity(m,v,vf,patches[vpid[v]],pid,plane_tol,cavity);
        if(rc==1) { rej.topology++; continue; }
        if(rc==2) { rej.slab++; continue; }
        removed.push_back(v); additions.insert(additions.end(),cavity.begin(),cavity.end()); blocked[v]=1; for(int u:nbr[v]) blocked[u]=1;
    }
    for(int v:removed) for(int f:vf[v]) m.f[f]={-1,-1,-1};
    m.f.insert(m.f.end(),additions.begin(),additions.end()); pp_compact(m);
    fprintf(stderr,"v319 patch: patches=%d candidates=%d accepted=%d removed=%d rejects{boundary=%d,ring=%d,silhouette=%d,topology=%d,plane_slab=%d,conflict=%d} output=%dv/%df\n",(int)patches.size(),(int)candidates.size(),(int)removed.size(),(int)removed.size(),rej.boundary,rej.ring,rej.silhouette,rej.topology,rej.slab,rej.conflict,(int)m.p.size(),(int)m.f.size());
    return (int)removed.size();
}

#ifndef QEM_V319_ENTRYPOINT
#define QEM_V319_ENTRYPOINT main
#endif
int QEM_V319_ENTRYPOINT() {
    FILE* captured=tmpfile();
    if(!captured) return v278_baseline_main();
    fflush(stdout); int saved=PP_DUP(PP_FILENO(stdout));
    if(saved<0 || PP_DUP2(PP_FILENO(captured),PP_FILENO(stdout))<0) { if(saved>=0) PP_CLOSE(saved); fclose(captured); return v278_baseline_main(); }
    int rc=v278_baseline_main(); fflush(stdout); PP_DUP2(saved,PP_FILENO(stdout)); PP_CLOSE(saved);
    if(rc!=0) { pp_copy(captured); fclose(captured); return rc; }
    PPMesh mesh;
    if(!pp_read_mesh(captured,mesh)) { fprintf(stderr,"v319: unable to parse v278 output; using fallback\n"); pp_copy(captured); fclose(captured); return 0; }
    int removed=pp_analyze_and_reconstruct(mesh);
    if(removed<=0 || mesh.p.size()<4 || mesh.f.size()<4) pp_copy(captured); else pp_write(mesh);
    fclose(captured); return 0;
}
