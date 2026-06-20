// IMC 2026 QEM Solver v8 - Normal-Aware with Quadric Recomputation
// v5/v7 showed flip check limits compression to ~1%.
// v8 key innovations:
// 1. Periodic quadric recomputation from current mesh (not accumulated from original)
//    → QEM errors remain accurate for highly simplified meshes
// 2. Target-position flip check (use actual target, not v1's old position)
// 3. Fallback positions: QEM optimal → v0 → v1 → midpoint
// 4. Combined quadric recomputation + heap rebuild every nv/8
//
// Core insight: After 90%+ reduction, accumulated quadrics represent original
// face planes that no longer exist. Recomputing quadrics from current geometry
// gives accurate costs and allows the algorithm to continue simplifying.
//
// Compile: g++ -O3 -std=c++17 qem_v8.cpp -o qem_v8
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <algorithm>
using namespace std;

struct Vec3{float x,y,z;};
static inline Vec3 operator-(Vec3 a,Vec3 b){return{a.x-b.x,a.y-b.y,a.z-b.z};}
static inline Vec3 cross(Vec3 a,Vec3 b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static inline float dot(Vec3 a,Vec3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static inline float len2(Vec3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

struct Quadric{float a=0,b=0,c=0,d=0,e=0,f=0,g=0,h=0,i=0,j=0;};
static void qAdd(Quadric& q,const Quadric& r){q.a+=r.a;q.b+=r.b;q.c+=r.c;q.d+=r.d;q.e+=r.e;q.f+=r.f;q.g+=r.g;q.h+=r.h;q.i+=r.i;q.j+=r.j;}
static void qClear(Quadric& q){q.a=q.b=q.c=q.d=q.e=q.f=q.g=q.h=q.i=q.j=0;}
static float qEval(const Quadric& q,float x,float y,float z){return q.a*x*x+2*q.b*x*y+2*q.c*x*z+2*q.d*x+q.e*y*y+2*q.f*y*z+2*q.g*y+q.h*z*z+2*q.i*z+q.j;}
static void qPlane(Quadric& q,float nx,float ny,float nz,float nd,float w){q.a+=w*nx*nx;q.b+=w*nx*ny;q.c+=w*nx*nz;q.d+=w*nx*nd;q.e+=w*ny*ny;q.f+=w*ny*nz;q.g+=w*ny*nd;q.h+=w*nz*nz;q.i+=w*nz*nd;q.j+=w*nd*nd;}

struct Mesh{vector<float> vx,vy,vz;vector<int> fi,fj,fk;int nv()const{return(int)vx.size();}int nf()const{return(int)fi.size();}Vec3 vpos(int i)const{return{vx[i],vy[i],vz[i]};}};

static vector<char> buf;
static void load(Mesh& m){
    buf.clear();buf.reserve(1<<27);char tmp[1<<16];size_t n;
    while((n=fread(tmp,1,sizeof(tmp),stdin))>0)buf.insert(buf.end(),tmp,tmp+n);
    buf.push_back(0);char*p=buf.data();
    long nv=strtol(p,&p,10),nf=strtol(p,&p,10);
    m.vx.resize(nv);m.vy.resize(nv);m.vz.resize(nv);m.fi.resize(nf);m.fj.resize(nf);m.fk.resize(nf);
    for(long i=0;i<nv;++i){while(*p&&*p<=' ')++p;++p;m.vx[i]=(float)strtod(p,&p);m.vy[i]=(float)strtod(p,&p);m.vz[i]=(float)strtod(p,&p);}
    for(long i=0;i<nf;++i){while(*p&&*p<=' ')++p;++p;m.fi[i]=(int)strtol(p,&p,10)-1;m.fj[i]=(int)strtol(p,&p,10)-1;m.fk[i]=(int)strtol(p,&p,10)-1;}
}
static void save(const Mesh& m){
    string out;out.reserve(m.nv()*40+m.nf()*24+32);char l[96];
    int n=snprintf(l,sizeof l,"%d %d\n",m.nv(),m.nf());out.append(l,n);
    for(int i=0;i<m.nv();++i){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",m.vx[i],m.vy[i],m.vz[i]);out.append(l,n);}
    for(int i=0;i<m.nf();++i){n=snprintf(l,sizeof l,"f %d %d %d\n",m.fi[i]+1,m.fj[i]+1,m.fk[i]+1);out.append(l,n);}
    fwrite(out.data(),1,out.size(),stdout);
}

struct Collapse{float error;int v0,v1;float tx,ty,tz;};

// Flip check using TARGET position (tx,ty,tz) instead of v1's old position
static inline bool hasTriangleFlip(const float* vx,const float* vy,const float* vz,
                                    int v0,int v1,int a,int b,
                                    float tx,float ty,float tz){
    float ex=vx[b]-vx[a],ey=vy[b]-vy[a],ez=vz[b]-vz[a];
    float ecx=vx[v0]-vx[a],ecy=vy[v0]-vy[a],ecz=vz[v0]-vz[a];
    float edx=tx-vx[a],edy=ty-vy[a],edz=tz-vz[a];
    float nbc_x=ey*ecz-ez*ecy,nbc_y=ez*ecx-ex*ecz,nbc_z=ex*ecy-ey*ecx;
    float nbd_x=ey*edz-ez*edy,nbd_y=ez*edx-ex*edz,nbd_z=ex*edy-ey*edx;
    float ndp=nbc_x*nbd_x+nbc_y*nbd_y+nbc_z*nbd_z;
    float nbc2=nbc_x*nbc_x+nbc_y*nbc_y+nbc_z*nbc_z;
    float nbd2=nbd_x*nbd_x+nbd_y*nbd_y+nbd_z*nbd_z;
    return ndp<=0.0f*sqrtf(nbc2*nbd2);
}

static Collapse computeCollapse(const Quadric& q0,const Quadric& q1,float x0,float y0,float z0,float x1,float y1,float z1){
    Quadric q=q0;qAdd(q,q1);
    float det=q.a*(q.e*q.h-q.f*q.f)-q.b*(q.b*q.h-q.f*q.c)+q.c*(q.b*q.f-q.e*q.c);
    Collapse c;
    if(fabsf(det)>1e-10f){float inv=1.0f/det;
        c.tx=((-q.d)*(q.e*q.h-q.f*q.f)-q.b*((-q.g)*q.h-q.f*(-q.i))+q.c*((-q.g)*q.f-q.e*(-q.i)))*inv;
        c.ty=(q.a*((-q.g)*q.h-q.f*(-q.i))-(-q.d)*(q.b*q.h-q.f*q.c)+q.c*(q.b*(-q.i)-(-q.g)*q.c))*inv;
        c.tz=(q.a*(q.e*(-q.i)-(-q.g)*q.f)-q.b*(q.b*(-q.i)-(-q.g)*q.c)+(-q.d)*(q.b*q.f-q.e*q.c))*inv;
    }else{c.tx=(x0+x1)*0.5f;c.ty=(y0+y1)*0.5f;c.tz=(z0+z1)*0.5f;}
    c.error=qEval(q,c.tx,c.ty,c.tz);if(c.error<0)c.error=0;
    return c;
}

static Mesh simplify(Mesh& src,int target_v){
    int nv=src.nv(),nf=src.nf();
    if(nv<=target_v||nv<=4)return src;

    // Per-vertex face tracking
    vector<vector<int>> vf_vec(nv);
    vector<unordered_set<int>> vf_set(nv);
    for(int i=0;i<nf;i++){
        vf_vec[src.fi[i]].push_back(i);vf_set[src.fi[i]].insert(i);
        vf_vec[src.fj[i]].push_back(i);vf_set[src.fj[i]].insert(i);
        vf_vec[src.fk[i]].push_back(i);vf_set[src.fk[i]].insert(i);
    }

    // Compute initial quadrics from original mesh
    vector<Quadric> quadrics(nv);
    for(int i=0;i<nf;i++){
        Vec3 p0=src.vpos(src.fi[i]),p1=src.vpos(src.fj[i]),p2=src.vpos(src.fk[i]);
        Vec3 n=cross(p1-p0,p2-p0);float area2=len2(n);
        if(area2<1e-20f)continue;
        float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
        float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
        qPlane(quadrics[src.fi[i]],nx,ny,nz,nd,w);
        qPlane(quadrics[src.fj[i]],nx,ny,nz,nd,w);
        qPlane(quadrics[src.fk[i]],nx,ny,nz,nd,w);
    }

    // Working state
    vector<float> wx=src.vx,wy=src.vy,wz=src.vz;
    vector<int> fa(nf),fb(nf),fc(nf);
    for(int i=0;i<nf;i++){fa[i]=src.fi[i];fb[i]=src.fj[i];fc[i]=src.fk[i];}

    vector<float> best_error(nv,1e38f);
    vector<int> alive(nv,1),rep(nv);
    for(int i=0;i<nv;i++)rep[i]=i;
    auto find_rep=[&](int x)->int{
        while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}
        return x;
    };

    // Binary heap
    struct HE{float err;int a,b;};
    vector<HE> heap;heap.reserve(nf*2);
    unordered_set<uint64_t> in_heap;

    auto push_edge=[&](int a,int b){
        if(a==b)return;if(a>b)swap(a,b);
        uint64_t key=((uint64_t)(unsigned)a<<32)|(unsigned)b;
        if(in_heap.count(key))return;in_heap.insert(key);
        Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
        float&ba=best_error[a],&bb=best_error[b];
        if(c.error<ba||c.error<bb){
            if(c.error<ba)ba=c.error;if(c.error<bb)bb=c.error;
            heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),[](const HE& x,const HE& y){return x.err>y.err;});
        }
    };

    // Push initial edges
    for(int i=0;i<nf;i++){
        int v[3]={src.fi[i],src.fj[i],src.fk[i]};
        for(int k=0;k<3;k++){
            int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(unsigned)a<<32)|(unsigned)b;
            if(in_heap.count(key))continue;in_heap.insert(key);
            Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
            best_error[a]=min(best_error[a],c.error);best_error[b]=min(best_error[b],c.error);
            heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),[](const HE& x,const HE& y){return x.err>y.err;});
        }
    }

    vector<int> sf_vec,sn_vec,nb_vec;
    vector<char> sf_mark(nf,0);

    int cur_v=nv,iters=0;
    int max_iter=nv>500000?min(nv*50,80000000):min(nv*15,8000000);

    // Periodic quadric recomputation + heap rebuild
    int rebuild_cnt=0,rebuild_every=max(2000,nv/8);
    int total_rebuilds=0,max_rebuilds=40; // safety limit

    auto rebuild_all=[&](){
        // Recompute quadrics from CURRENT mesh geometry
        for(int i=0;i<nv;i++)if(alive[i])qClear(quadrics[i]);
        for(int i=0;i<nf;i++){
            int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
            if(ra==rb||rb==rc||ra==rc)continue;
            Vec3 p0{wx[ra],wy[ra],wz[ra]},p1{wx[rb],wy[rb],wz[rb]},p2{wx[rc],wy[rc],wz[rc]};
            Vec3 n=cross(p1-p0,p2-p0);float area2=len2(n);
            if(area2<1e-20f)continue;
            float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
            float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
            qPlane(quadrics[ra],nx,ny,nz,nd,w);
            qPlane(quadrics[rb],nx,ny,nz,nd,w);
            qPlane(quadrics[rc],nx,ny,nz,nd,w);
        }
        // Rebuild heap
        heap.clear();in_heap.clear();
        fill(best_error.begin(),best_error.end(),1e38f);
        for(int i=0;i<nf;i++){
            int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
            if(ra==rb||rb==rc||ra==rc)continue;
            int v[3]={ra,rb,rc};
            for(int k=0;k<3;k++){
                int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
                uint64_t key=((uint64_t)(unsigned)a<<32)|(unsigned)b;
                if(in_heap.count(key))continue;in_heap.insert(key);
                Collapse cc=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
                float&ba=best_error[a],&bb=best_error[b];
                if(cc.error<ba||cc.error<bb){
                    if(cc.error<ba)ba=cc.error;if(cc.error<bb)bb=cc.error;
                    heap.push_back({cc.error,a,b});
                }
            }
        }
        make_heap(heap.begin(),heap.end(),[](const HE& x,const HE& y){return x.err>y.err;});
    };

    auto check_flips=[&](int r0,int r1,float tx,float ty,float tz)->bool{
        for(int fi:vf_vec[r0]){
            if(sf_mark[fi])continue;
            int v[3]={fa[fi],fb[fi],fc[fi]};
            int o1=-1,o2=-1;
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r==r0)continue;if(o1<0)o1=r;else o2=r;}
            if(o1<0||o2<0)continue;
            if(hasTriangleFlip(wx.data(),wy.data(),wz.data(),o1,o2,r0,r1,tx,ty,tz))return true;
        }
        for(int fi:vf_vec[r1]){
            if(sf_mark[fi])continue;
            int v[3]={fa[fi],fb[fi],fc[fi]};
            int o1=-1,o2=-1;
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r==r1)continue;if(o1<0)o1=r;else o2=r;}
            if(o1<0||o2<0)continue;
            if(hasTriangleFlip(wx.data(),wy.data(),wz.data(),o1,o2,r1,r0,tx,ty,tz))return true;
        }
        return false;
    };

    while(cur_v>target_v&&!heap.empty()&&iters<max_iter){
        iters++;
        pop_heap(heap.begin(),heap.end(),[](const HE& x,const HE& y){return x.err>y.err;});
        HE top=heap.back();heap.pop_back();
        int r0=find_rep(top.a),r1=find_rep(top.b);
        if(r0==r1||!alive[r0]||!alive[r1])continue;
        if(top.err>best_error[r0]&&top.err>best_error[r1])continue;
        if(r0>r1)swap(r0,r1);

        // Link condition
        sf_vec.clear();
        const auto& vfs0=vf_set[r0],&vfs1=vf_set[r1];
        if(vf_vec[r0].size()<vf_vec[r1].size()){
            for(int fi:vf_vec[r0])if(vfs1.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        }else{
            for(int fi:vf_vec[r1])if(vfs0.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        }
        sn_vec.clear();
        for(int fi:sf_vec){
            int v[3]={fa[fi],fb[fi],fc[fi]};
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r!=r0&&r!=r1)sn_vec.push_back(r);}
        }
        sort(sn_vec.begin(),sn_vec.end());
        sn_vec.erase(unique(sn_vec.begin(),sn_vec.end()),sn_vec.end());
        if((int)sn_vec.size()!=(int)sf_vec.size()){
            for(int fi:sf_vec)sf_mark[fi]=0;
            continue;
        }

        // Compute optimal position
        Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);

        // Flip check with target position + fallback positions
        bool flips=check_flips(r0,r1,c.tx,c.ty,c.tz);
        if(flips){
            // Fallback 1: collapse to v0 position
            if(!check_flips(r0,r1,wx[r0],wy[r0],wz[r0])){
                c.tx=wx[r0];c.ty=wy[r0];c.tz=wz[r0];
                flips=false;
            }
        }
        if(flips){
            // Fallback 2: collapse to v1 position
            if(!check_flips(r0,r1,wx[r1],wy[r1],wz[r1])){
                c.tx=wx[r1];c.ty=wy[r1];c.tz=wz[r1];
                flips=false;
            }
        }
        if(flips){
            // Fallback 3: midpoint
            float mx=(wx[r0]+wx[r1])*0.5f,my=(wy[r0]+wy[r1])*0.5f,mz=(wz[r0]+wz[r1])*0.5f;
            if(!check_flips(r0,r1,mx,my,mz)){
                c.tx=mx;c.ty=my;c.tz=mz;
                flips=false;
            }
        }
        if(flips){
            for(int fi:sf_vec)sf_mark[fi]=0;
            continue;
        }

        // Execute collapse r1→r0
        wx[r0]=c.tx;wy[r0]=c.ty;wz[r0]=c.tz;
        qAdd(quadrics[r0],quadrics[r1]);alive[r1]=0;rep[r1]=r0;

        // Move faces from r1 to r0
        vector<int> r1f=vf_vec[r1];
        for(int fi:r1f){
            if(fa[fi]==r1)fa[fi]=r0;if(fb[fi]==r1)fb[fi]=r0;if(fc[fi]==r1)fc[fi]=r0;
            vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);
            vf_set[r1].erase(fi);
        }
        vf_vec[r1].clear();

        // Remove degenerate faces from r0
        vector<int> r0f=vf_vec[r0];
        vf_vec[r0].clear();vf_set[r0].clear();
        for(int fi:r0f){
            int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra==rb||rb==rc||ra==rc)continue;
            vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);
        }

        // Find new neighbors and push updated edges
        nb_vec.clear();
        for(int fi:vf_vec[r0]){
            int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra!=r0)nb_vec.push_back(ra);if(rb!=r0)nb_vec.push_back(rb);if(rc!=r0)nb_vec.push_back(rc);
        }
        sort(nb_vec.begin(),nb_vec.end());
        nb_vec.erase(unique(nb_vec.begin(),nb_vec.end()),nb_vec.end());

        for(int x:nb_vec){int a=r0,b=x;if(a>b)swap(a,b);in_heap.erase(((uint64_t)(unsigned)a<<32)|(unsigned)b);}
        for(int x:nb_vec)push_edge(r0,x);

        for(int fi:sf_vec)sf_mark[fi]=0;
        cur_v--;

        // Periodic quadric recomputation + heap rebuild
        if(++rebuild_cnt>=rebuild_every&&cur_v>target_v&&total_rebuilds<max_rebuilds){
            rebuild_cnt=0;total_rebuilds++;
            rebuild_all();
        }
    }

    // Pack result
    vector<int> nid(nv,-1);Mesh result;
    for(int i=0;i<nv;i++){
        int r=find_rep(i);
        if(alive[r]&&nid[r]<0){nid[r]=result.nv();result.vx.push_back(wx[r]);result.vy.push_back(wy[r]);result.vz.push_back(wz[r]);}
    }
    struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_set<uint64_t,PHash> seen_f;
    for(int i=0;i<nf;i++){
        int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
        int na=nid[ra],nb2=nid[rb],nc=nid[rc];
        if(na<0||nb2<0||nc<0||na==nb2||nb2==nc||na==nc)continue;
        int mn=min({na,nb2,nc}),mx=max({na,nb2,nc}),md=na+nb2+nc-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(seen_f.count(key))continue;seen_f.insert(key);
        result.fi.push_back(na);result.fj.push_back(nb2);result.fk.push_back(nc);
    }
    return result;
}

int main(){
    Mesh src;load(src);int nv=src.nv();
    if(nv<=4){save(src);return 0;}

    // Aggressive keep_ratio — v8 hopes to achieve more with better quadrics
    double keep_ratio;
    if(nv>500000)      keep_ratio=0.002;   // 0.2% → target 2200
    else if(nv>100000) keep_ratio=0.005;   // 0.5%
    else if(nv>10000)  keep_ratio=0.01;    // 1%
    else if(nv>1000)   keep_ratio=0.025;   // 2.5%
    else if(nv>100)    keep_ratio=0.08;    // 8%
    else if(nv>20)     keep_ratio=0.20;    // 20%
    else               keep_ratio=0.40;    // 40%

    int target_v=max(4,(int)(nv*keep_ratio));
    Mesh result=simplify(src,target_v);
    save(result);
    return 0;
}
