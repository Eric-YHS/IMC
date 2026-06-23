// IMC 2026 v321 - view-aware vertex locking + meshopt for 45k-100k.
// Based on v278.  For the medium-large scale that the custom EC path handles
// conservatively (target 50% vertices), we replace the EC branch with
// meshoptimizer guided by a 6-view low-resolution edge/silhouette mask.
// Vertices that lie on rendered depth/normal edges or silhouettes are locked,
// allowing meshopt to aggressively simplify the remaining surface without
// destroying the perceptual features measured by the official evaluator.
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
#include <functional>
#include "meshoptimizer.h"
using namespace std;

struct V3{float x,y,z;};
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V3 operator+(V3 a,V3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
inline V3 operator*(V3 a,float f){return {a.x*f,a.y*f,a.z*f};}
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}
inline float len(V3 v){return sqrtf(v.x*v.x+v.y*v.y+v.z*v.z);}

struct KH{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};

struct Q{
    float a11,a12,a13,a14,a22,a23,a24,a33,a34,a44;
    Q(){a11=a12=a13=a14=a22=a23=a24=a33=a34=a44=0;}
    Q(float nx,float ny,float nz,float d){
        a11=nx*nx;a12=nx*ny;a13=nx*nz;a14=nx*d;
        a22=ny*ny;a23=ny*nz;a24=ny*d;
        a33=nz*nz;a34=nz*d;
        a44=d*d;
    }
    Q operator+(const Q&o)const{
        Q r;r.a11=a11+o.a11;r.a12=a12+o.a12;r.a13=a13+o.a13;r.a14=a14+o.a14;
        r.a22=a22+o.a22;r.a23=a23+o.a23;r.a24=a24+o.a24;
        r.a33=a33+o.a33;r.a34=a34+o.a34;r.a44=a44+o.a44;
        return r;
    }
    float eval(V3 v)const{
        return a11*v.x*v.x+2*a12*v.x*v.y+2*a13*v.x*v.z+2*a14*v.x
              +a22*v.y*v.y+2*a23*v.y*v.z+2*a24*v.y
              +a33*v.z*v.z+2*a34*v.z+a44;
    }
};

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

// ---------------------------------------------------------------------------
// Low-resolution 6-view rasterizer for view-aware vertex locking.
// ---------------------------------------------------------------------------
struct ViewFrame {
    vector<float> depth;   // per-pixel depth (camera-space positive)
    vector<V3> normal;     // face normal of closest triangle
    vector<char> mask;     // foreground mask
};

static inline V3 v321_normalize(V3 a){float l=len(a);return l>1e-20f?a*(1.0f/l):V3{0,0,0};}

static void v321_camera_basis(int view,V3& axis,V3& right,V3& up){
    static const V3 dirs[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    axis=dirs[view];
    V3 fwd=axis*(-1.0f);
    V3 guide=fabsf(fwd.y)<0.99f?V3{0,1,0}:V3{0,0,1};
    right=v321_normalize(cross(fwd,guide));
    up=cross(right,fwd);
}

static inline float v321_cross2(float ax,float ay,float bx,float by,float cx,float cy){
    return (bx-ax)*(cy-ay)-(by-ay)*(cx-ax);
}

static ViewFrame v321_render_view(const float* vx,const float* vy,const float* vz,
                                  const int* fi,const int* fj,const int* fk,
                                  int nv,int nf,int view,int res){
    ViewFrame out;
    out.depth.assign(res*res,255.0f);
    out.normal.assign(res*res,{0,0,0});
    out.mask.assign(res*res,0);

    V3 axis,right,up;
    v321_camera_basis(view,axis,right,up);
    const float focal=800.0f*res/1024.0f;   // scale official 800 px focal to res
    const float center=0.5f*res;

    struct Proj{float x,y,z;};
    vector<Proj> q(nv);
    for(int i=0;i<nv;i++){
        V3 d={vx[i]-axis.x*2.5f,vy[i]-axis.y*2.5f,vz[i]-axis.z*2.5f};
        float z=dot(d,axis*(-1.0f));
        z=max(z,1e-5f);
        q[i]={focal*dot(d,right)/z+center,focal*dot(d,up)/z+center,z};
    }

    for(int i=0;i<nf;i++){
        Proj a=q[fi[i]],b=q[fj[i]],c=q[fk[i]];
        if(a.z<=0||b.z<=0||c.z<=0) continue;
        float area=v321_cross2(a.x,a.y,b.x,b.y,c.x,c.y);
        if(fabsf(area)<1e-10f) continue;

        int x0=max(0,(int)floorf(min(a.x,min(b.x,c.x))));
        int x1=min(res-1,(int)ceilf(max(a.x,max(b.x,c.x))));
        int y0=max(0,(int)floorf(min(a.y,min(b.y,c.y))));
        int y1=min(res-1,(int)ceilf(max(a.y,max(b.y,c.y))));

        V3 p0={vx[fi[i]],vy[fi[i]],vz[fi[i]]};
        V3 p1={vx[fj[i]],vy[fj[i]],vz[fj[i]]};
        V3 p2={vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);
        float nl=len(n);
        if(nl<1e-20f) continue;
        n=n*(1.0f/nl);

        for(int y=y0;y<=y1;y++){
            for(int x=x0;x<=x1;x++){
                float px=x+0.5f,py=y+0.5f;
                float w0=v321_cross2(b.x,b.y,c.x,c.y,px,py)/area;
                float w1=v321_cross2(c.x,c.y,a.x,a.y,px,py)/area;
                float w2=1.0f-w0-w1;
                if(w0<-1e-5f||w1<-1e-5f||w2<-1e-5f) continue;
                float inv=w0/a.z+w1/b.z+w2/c.z;
                if(inv<=1e-10f) continue;
                float z=1.0f/inv;
                int idx=y*res+x;
                if(z<out.depth[idx]){
                    out.depth[idx]=z;
                    out.mask[idx]=1;
                    out.normal[idx]=n;
                }
            }
        }
    }
    return out;
}

// Build a 6-view edge/silhouette importance mask and lock vertices that land on
// important pixels.  Returns the number of locked vertices.
static int v321_lock_view_important(const float* vx, const float* vy, const float* vz,
                                    const int* fi, const int* fj, const int* fk,
                                    int nv, int nf, vector<unsigned char>& lock) {
    const int RES = 128;
    const float depth_edge_thr = 0.004f;      // relative depth jump considered an edge
    const float normal_edge_thr = 0.985f;     // dot < thr => normal edge

    lock.assign(nv, 0);
    vector<ViewFrame> frames;
    for (int v = 0; v < 6; v++)
        frames.push_back(v321_render_view(vx, vy, vz, fi, fj, fk, nv, nf, v, RES));

    // Per-view edge masks.
    vector<vector<char>> edge_mask(6, vector<char>(RES * RES, 0));
    for (int v = 0; v < 6; v++) {
        const ViewFrame& f = frames[v];
        for (int y = 0; y < RES; y++) {
            for (int x = 0; x < RES; x++) {
                int idx = y * RES + x;
                if (!f.mask[idx]) continue;
                bool edge = false;
                for (int d = 0; d < 4 && !edge; d++) {
                    int nx = x + (d == 0) - (d == 1);
                    int ny = y + (d == 2) - (d == 3);
                    if (nx < 0 || nx >= RES || ny < 0 || ny >= RES) continue;
                    int j = ny * RES + nx;
                    if (f.mask[idx] != f.mask[j]) { edge = true; break; }
                    if (dot(f.normal[idx], f.normal[j]) < normal_edge_thr) { edge = true; break; }
                    if (fabsf(f.depth[idx] - f.depth[j]) > depth_edge_thr) { edge = true; break; }
                }
                edge_mask[v][idx] = edge ? 1 : 0;
            }
        }
    }

    // For each vertex, project to each view; if it lands on (or next to) an edge
    // pixel, lock it.  This is O(nv * views) instead of O(pixels * nv).
    vector<char> important(nv, 0);
    for (int v = 0; v < 6; v++) {
        V3 axis, right, up;
        v321_camera_basis(v, axis, right, up);
        const float focal = 800.0f * RES / 1024.0f;
        const float center = 0.5f * RES;
        const vector<char>& em = edge_mask[v];

        for (int i = 0; i < nv; i++) {
            V3 d = {vx[i] - axis.x * 2.5f, vy[i] - axis.y * 2.5f, vz[i] - axis.z * 2.5f};
            float z = dot(d, axis * (-1.0f));
            if (z <= 1e-5f) continue;
            int u = (int)floorf(focal * dot(d, right) / z + center);
            int vv = (int)floorf(focal * dot(d, up) / z + center);
            bool hit = false;
            for (int dy = -1; dy <= 1 && !hit; dy++) {
                for (int dx = -1; dx <= 1 && !hit; dx++) {
                    int x = u + dx, y = vv + dy;
                    if (x < 0 || x >= RES || y < 0 || y >= RES) continue;
                    if (em[y * RES + x]) hit = true;
                }
            }
            if (hit) important[i] = 1;
        }
    }

    int locked = 0;
    for (int i = 0; i < nv; i++)
        if (important[i]) { lock[i] = meshopt_SimplifyVertex_Lock; locked++; }
    fprintf(stderr, "v321 view locks: %d / %d vertices locked\n", locked, nv);
    return locked;
}

// ---------------------------------------------------------------------------
// Meshoptimizer output used for all scales.  For 45k-100k it uses view locks.
// ---------------------------------------------------------------------------
static void output_meshoptimizer(const float* vx,const float* vy,const float* vz,
                                 const int* fi,const int* fj,const int* fk,int nv,int nf){
    vector<float> positions((size_t)nv*3);
    vector<unsigned int> indices((size_t)nf*3);
    for(int i=0;i<nv;i++){positions[3*i]=vx[i];positions[3*i+1]=vy[i];positions[3*i+2]=vz[i];}
    for(int i=0;i<nf;i++){indices[3*i]=(unsigned)fi[i];indices[3*i+1]=(unsigned)fj[i];indices[3*i+2]=(unsigned)fk[i];}
    vector<unsigned int> simplified(indices.size());
    float error=0;
    vector<float> normals;

    size_t target_faces;
    float error_limit;
    bool use_locks=false;
    vector<unsigned char> vertex_lock;

    if(nv<10000){
        target_faces=max<size_t>(4,(size_t)nf*7109375/1000000000);
        error_limit=0.015f;
    }else if(nv<30000){
        target_faces=max<size_t>(4,(size_t)nf*38375/100000);
        error_limit=0.005f;
    }else if(nv<45000){
        target_faces=max<size_t>(4,(size_t)nf*174375/1000000);
        error_limit=0.006f;
    }else if(nv<=100000){
        // Medium-large: view-aware locking + aggressive meshopt.
        target_faces=max<size_t>(4,(size_t)nf*40/100);   // 40% faces first; tune later
        error_limit=0.002f;
        use_locks=true;
        v321_lock_view_important(vx,vy,vz,fi,fj,fk,nv,nf,vertex_lock);
    }else{
        // This branch should not be reached because EC is used for >100k in main.
        target_faces=max<size_t>(4,(size_t)nf*174375/1000000);
        error_limit=0.006f;
    }

    size_t target=target_faces*3;
    size_t count;

    // Always use normal attributes for meshes where it helps (large or locked).
    normals.assign((size_t)nv*3,0);
    for(int i=0;i<nf;i++){
        V3 a{vx[fi[i]],vy[fi[i]],vz[fi[i]]},b{vx[fj[i]],vy[fj[i]],vz[fj[i]]},c{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(b-a,c-a);float l=len(n);if(l<1e-20f)continue;n=n*(1.0f/l);
        for(int v:{fi[i],fj[i],fk[i]}){normals[3*v]+=n.x;normals[3*v+1]+=n.y;normals[3*v+2]+=n.z;}
    }
    for(int i=0;i<nv;i++){V3 n{normals[3*i],normals[3*i+1],normals[3*i+2]};float l=len(n);if(l>1e-20f){normals[3*i]/=l;normals[3*i+1]/=l;normals[3*i+2]/=l;}}
    float weights[3]={4,4,4};

    if(use_locks){
        count=meshopt_simplifyWithAttributes(simplified.data(),indices.data(),indices.size(),
                                             positions.data(),(size_t)nv,3*sizeof(float),
                                             normals.data(),3*sizeof(float),weights,3,
                                             vertex_lock.data(),target,error_limit,
                                             meshopt_SimplifyLockBorder,&error);
    }else if(nv>100000){
        count=meshopt_simplifyWithAttributes(simplified.data(),indices.data(),indices.size(),
                                             positions.data(),(size_t)nv,3*sizeof(float),
                                             normals.data(),3*sizeof(float),weights,3,
                                             nullptr,target,error_limit,0,&error);
    }else{
        count=meshopt_simplify(simplified.data(),indices.data(),indices.size(),
                               positions.data(),(size_t)nv,3*sizeof(float),
                               target,error_limit,0,&error);
    }
    simplified.resize(count);

    vector<int> remap(nv,-1);
    vector<float> ox,oy,oz;
    for(unsigned int v:simplified)if(remap[v]<0){remap[v]=(int)ox.size();ox.push_back(positions[3*v]);oy.push_back(positions[3*v+1]);oz.push_back(positions[3*v+2]);}
    vector<int> ofi,ofj,ofk;
    unordered_set<uint64_t,KH> seen;
    for(size_t i=0;i+2<simplified.size();i+=3){
        int a=remap[simplified[i]],b=remap[simplified[i+1]],c=remap[simplified[i+2]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        int lo=min({a,b,c}),hi=max({a,b,c}),mid=a+b+c-lo-hi;
        uint64_t key=((uint64_t)lo<<40)|((uint64_t)mid<<20)|(uint64_t)hi;
        if(!seen.insert(key).second)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
    if(ox.size()<4||ofi.size()<4){
        ox.assign(vx,vx+nv);oy.assign(vy,vy+nv);oz.assign(vz,vz+nv);
        ofi.assign(fi,fi+nf);ofj.assign(fj,fj+nf);ofk.assign(fk,fk+nf);
    }
    fprintf(stderr,"v321 meshopt: %dv/%df -> %dv/%df error=%.6f\n",nv,nf,(int)ox.size(),(int)ofi.size(),error);
    string out;out.reserve(ox.size()*40+ofi.size()*24+32);char line[96];
    int n=snprintf(line,sizeof line,"%d %d\n",(int)ox.size(),(int)ofi.size());out.append(line,n);
    for(int i=0;i<(int)ox.size();i++){n=snprintf(line,sizeof line,"v %.10g %.10g %.10g\n",ox[i],oy[i],oz[i]);out.append(line,n);}
    for(int i=0;i<(int)ofi.size();i++){n=snprintf(line,sizeof line,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(line,n);}
    fwrite(out.data(),1,out.size(),stdout);
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    // Use view-aware meshopt for the scale where EC is most conservative.
    if(nv<45000 || (nv>=45000 && nv<=100000)){
        output_meshoptimizer(sx,sy,sz,ifi,ifj,ifk,nv,nf);
        delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;
        return 0;
    }

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_ratio=0.050f;
    int target_nv=max(100,nv/20);
    if(nv>=10000 && nv<=100000){
        haus_ratio=0.020f;
        target_nv=max(100,(int)ceilf(0.50f*nv));
    }
    float haus_limit2=(haus_ratio*diag)*(haus_ratio*diag);
    fprintf(stderr,"v321 EC fallback: nv=%d nf=%d diag=%.3f target=%d haus=%.3f%%\n",nv,nf,diag,target_nv,100*haus_ratio);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    vector<Q> quad(nv);
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);
        float area2=len2(n);
        if(area2<1e-30f)continue;
        float il=1.0f/sqrtf(area2);
        Q q(n.x*il,n.y*il,n.z*il,-dot({n.x*il,n.y*il,n.z*il},p0));
        quad[fi[i]]=quad[fi[i]]+q;
        quad[fj[i]]=quad[fj[i]]+q;
        quad[fk[i]]=quad[fk[i]]+q;
    }

    vector<int> parent(nv);
    vector<float> max_d2(nv,0);
    vector<V3> rep_pos(nv);
    for(int i=0;i<nv;i++){parent[i]=i;rep_pos[i]={vx[i],vy[i],vz[i]};}

    function<int(int)> uf_find=[&](int x){
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    };
    auto uf_unite=[&](int a,int b,float nd2,V3 rpos){
        a=uf_find(a);b=uf_find(b);
        if(a==b)return;
        if(a<b)swap(a,b);
        parent[a]=b;
        max_d2[b]=nd2;
        rep_pos[b]=rpos;
    };

    struct Edge{float cost;int a;int b;};
    vector<Edge> edges;
    unordered_set<uint64_t,KH> edge_set;
    for(int i=0;i<nf;i++){
        for(int k=0;k<3;k++){
            int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}
            if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
            if(edge_set.count(key))continue;
            edge_set.insert(key);
            V3 va{vx[a],vy[a],vz[a]},vb{vx[b],vy[b],vz[b]};
            float elen2=len2({vb.x-va.x,vb.y-va.y,vb.z-va.z});
            edges.push_back({elen2,a,b});
        }
    }
    sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;
    const int MAX_STALE=200000;
    int ei=0,stale=0;
    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>MAX_STALE)break;continue;}
        int ra=uf_find(e.a),rb=uf_find(e.b);
        if(ra==rb)continue;

        unordered_set<int> n_a,n_b;
        for(int fid:vf[e.a])if(f_alive[fid]){
            if(fi[fid]==e.a){n_a.insert(fj[fid]);n_a.insert(fk[fid]);}
            else if(fj[fid]==e.a){n_a.insert(fi[fid]);n_a.insert(fk[fid]);}
            else{n_a.insert(fi[fid]);n_a.insert(fj[fid]);}
        }
        for(int fid:vf[e.b])if(f_alive[fid]){
            if(fi[fid]==e.b){n_b.insert(fj[fid]);n_b.insert(fk[fid]);}
            else if(fj[fid]==e.b){n_b.insert(fi[fid]);n_b.insert(fk[fid]);}
            else{n_b.insert(fi[fid]);n_b.insert(fj[fid]);}
        }
        n_a.erase(e.a);n_a.erase(e.b);
        n_b.erase(e.a);n_b.erase(e.b);
        vector<int> common;
        for(int v:n_a)if(n_b.count(v))common.push_back(v);
        if(common.size()!=2)continue;

        V3 rA=rep_pos[ra],rB=rep_pos[rb];
        float dA2=max_d2[ra],dB2=max_d2[rb];
        float dA=sqrtf(dA2),dB=sqrtf(dB2);
        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
        float L2=len2(dir);
        if(L2<1e-20f){stale++;continue;}
        float L=sqrtf(L2);
        float t_opt=(dB-dA+L)/(2.0f*L);
        if(t_opt<0)t_opt=0;
        if(t_opt>1)t_opt=1;
        V3 new_pos={rA.x+t_opt*(rB.x-rA.x),rA.y+t_opt*(rB.y-rA.y),rA.z+t_opt*(rB.z-rA.z)};
        float ndA=dA+t_opt*L,ndB=dB+(1.0f-t_opt)*L;
        float nd2=max(ndA*ndA,ndB*ndB);
        if(nd2>haus_limit2){stale++;continue;}

        int keep=e.a,rem=e.b;
        v_alive[rem]=0;
        vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;
        quad[keep]=quad[keep]+quad[rem];

        for(int fid:vf[rem]){
            if(!f_alive[fid])continue;
            int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
            if(fa==rem)fa=keep;
            if(fb==rem)fb=keep;
            if(fc==rem)fc=keep;
            if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;}
            else{
                V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};
                if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;}
            }
        }
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);

        vector<int> clean_vf;
        for(int fid:vf[keep])if(f_alive[fid]){
            V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},
               p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},
               p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
            if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;}
            else{clean_vf.push_back(fid);}
        }
        vf[keep].swap(clean_vf);
        uf_unite(keep,rem,nd2,new_pos);
        cur_nv--;
        stale=0;
    }

    fprintf(stderr,"v321 EC fallback final nv=%d (from %d)\n",cur_nv,nv);

    // Planar cleanup for >100k (same as v278).
    {
        float planar_dot=0.997f;
        vector<Edge> planar_edges;
        unordered_set<uint64_t,KH> planar_seen;
        for(int i=0;i<nf;i++)if(f_alive[i]){
            int vv[3]={fi[i],fj[i],fk[i]};
            for(int k=0;k<3;k++){
                int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);
                uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
                if(planar_seen.insert(key).second)planar_edges.push_back({len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});
            }
        }
        sort(planar_edges.begin(),planar_edges.end(),[](const Edge&x,const Edge&y){return x.cost<y.cost;});
        int planar_ok=0;
        for(const Edge&e:planar_edges){
            int a=e.a,b=e.b;if(!v_alive[a]||!v_alive[b])continue;
            int incident=0;
            for(int id:vf[a])if(f_alive[id]){
                if(fi[id]==b||fj[id]==b||fk[id]==b)incident++;
            }
            if(incident<2)continue;
            unordered_set<int> na,nb;
            for(int id:vf[a])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)na.insert(z);}
            for(int id:vf[b])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)nb.insert(z);}
            int common=0;for(int z:na)if(nb.count(z))common++;
            if(common!=2)continue;
            V3 ref{0,0,0};bool have=false,flat=true;
            auto check_face=[&](int id){
                if(!f_alive[id]||!flat)return;
                V3 p{vx[fi[id]],vy[fi[id]],vz[fi[id]]},q{vx[fj[id]],vy[fj[id]],vz[fj[id]]},r{vx[fk[id]],vy[fk[id]],vz[fk[id]]};
                V3 n=cross(q-p,r-p);float l=len(n);if(l<1e-20f){flat=false;return;}n=n*(1.0f/l);
                if(!have){ref=n;have=true;}
                else if(dot(ref,n)<planar_dot)flat=false;
            };
            for(int id:vf[a])check_face(id);for(int id:vf[b])check_face(id);
            if(!flat||!have)continue;
            V3 np{0.5f*(vx[a]+vx[b]),0.5f*(vy[a]+vy[b]),0.5f*(vz[a]+vz[b])};
            int keep=a,rem=b;v_alive[rem]=0;vx[keep]=np.x;vy[keep]=np.y;vz[keep]=np.z;
            for(int id:vf[rem])if(f_alive[id]){
                if(fi[id]==rem)fi[id]=keep;if(fj[id]==rem)fj[id]=keep;if(fk[id]==rem)fk[id]=keep;
                if(fi[id]==fj[id]||fj[id]==fk[id]||fi[id]==fk[id])f_alive[id]=0;
            }
            for(int id:vf[rem])if(f_alive[id])vf[keep].push_back(id);
            vector<int> clean;for(int id:vf[keep])if(f_alive[id])clean.push_back(id);vf[keep].swap(clean);
            planar_ok++;
        }
        fprintf(stderr,"v321 EC planar collapses=%d\n",planar_ok);
    }

    vector<int> remap(nv,-1);
    vector<float> ovx,ovy,ovz;
    for(int i=0;i<nv;i++)if(v_alive[i]){remap[i]=(int)ovx.size();ovx.push_back(vx[i]);ovy.push_back(vy[i]);ovz.push_back(vz[i]);}
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++)if(f_alive[i]){
        int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        V3 p0{ovx[a],ovy[a],ovz[a]},p1{ovx[b],ovy[b],ovz[b]},p2{ovx[c],ovy[c],ovz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
    unordered_set<uint64_t,KH> seen;
    vector<int> dfi,dfj,dfk;
    for(int i=0;i<(int)ofi.size();i++){
        int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]});
        int md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(!seen.count(key)){seen.insert(key);dfi.push_back(ofi[i]);dfj.push_back(ofj[i]);dfk.push_back(ofk[i]);}
    }
    ofi.swap(dfi);ofj.swap(dfj);ofk.swap(dfk);
    vector<char> used(ovx.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> remap2(ovx.size(),-1);
    vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap2[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap2[ofi[i]],b=remap2[ofj[i]],c=remap2[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
    }
    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);

    if(ofi.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
