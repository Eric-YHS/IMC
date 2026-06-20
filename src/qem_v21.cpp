// IMC 2026 Solver v21 - QEM with Tangent-Plane Projection
//
// Key insight: the flip check prevents vertex movements that change face normals
// by >90°. If we constrain the vertex to move ONLY within the local tangent plane,
// face normals change minimally, allowing more collapses.
//
// For each edge collapse:
// 1. Compute QEM-optimal position p*
// 2. Compute local surface normal N at the edge midpoint
// 3. Project p* onto the tangent plane (perpendicular to N)
// 4. Check flips at projected position
// 5. If flips occur, interpolate toward edge midpoint
//
// The tangent plane projection keeps the vertex near the original surface,
// maintaining face normal consistency. This should allow more collapses than
// the unrestricted QEM position.
//
// Compile: g++ -O3 -std=c++17 qem_v21.cpp -o qem_v21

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
using namespace std;

struct V3{float x,y,z;};
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V3 operator+(V3 a,V3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
inline V3 operator*(V3 v,float s){return {v.x*s,v.y*s,v.z*s};}
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}
inline float len(V3 v){return sqrtf(v.x*v.x+v.y*v.y+v.z*v.z);}
inline V3 normalize(V3 v){float l=len(v);if(l<1e-20f)return{1,0,0};float il=1.0f/l;return{v.x*il,v.y*il,v.z*il};}

struct Quadric{float a=0,b=0,c=0,d=0,e=0,f=0,g=0,h=0,i=0,j=0;};
inline void qClear(Quadric& q){q.a=q.b=q.c=q.d=q.e=q.f=q.g=q.h=q.i=q.j=0;}
inline void qAdd(Quadric& a,const Quadric& b){a.a+=b.a;a.b+=b.b;a.c+=b.c;a.d+=b.d;a.e+=b.e;a.f+=b.f;a.g+=b.g;a.h+=b.h;a.i+=b.i;a.j+=b.j;}
inline float qEval(const Quadric& q,float x,float y,float z){
    return q.a*x*x+2*q.b*x*y+2*q.c*x*z+2*q.d*x+q.e*y*y+2*q.f*y*z+2*q.g*y+q.h*z*z+2*q.i*z+q.j;
}
inline void qPlane(Quadric& q,float nx,float ny,float nz,float nd,float w){
    float wx=w*nx,wy=w*ny,wz=w*nz,wd=w*nd;
    q.a+=wx*wx;q.b+=wx*wy;q.c+=wx*wz;q.d+=wx*wd;q.e+=wy*wy;q.f+=wy*wz;q.g+=wy*wd;q.h+=wz*wz;q.i+=wz*wd;q.j+=wd*wd;
}

static vector<char> buf;
static void load(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                  vector<int>&fi,vector<int>&fj,vector<int>&fk){
    buf.clear();buf.reserve(1<<27);char tmp[1<<16];size_t n;
    while((n=fread(tmp,1,sizeof(tmp),stdin))>0)buf.insert(buf.end(),tmp,tmp+n);
    buf.push_back(0);char*p=buf.data();
    long nv=strtol(p,&p,10),nf=strtol(p,&p,10);
    vx.resize(nv);vy.resize(nv);vz.resize(nv);fi.resize(nf);fj.resize(nf);fk.resize(nf);
    for(long i=0;i<nv;++i){while(*p&&*p<=' ')++p;++p;vx[i]=(float)strtod(p,&p);vy[i]=(float)strtod(p,&p);vz[i]=(float)strtod(p,&p);}
    for(long i=0;i<nf;++i){while(*p&&*p<=' ')++p;++p;fi[i]=(int)strtol(p,&p,10)-1;fj[i]=(int)strtol(p,&p,10)-1;fk[i]=(int)strtol(p,&p,10)-1;}
}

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

struct Collapse{float error,tx,ty,tz;int v0,v1;};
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

int main(){
    vector<float> src_vx,src_vy,src_vz;vector<int> src_fi,src_fj,src_fk;
    load(src_vx,src_vy,src_vz,src_fi,src_fj,src_fk);
    int nv=(int)src_vx.size(),nf=(int)src_fi.size();
    if(nv<=4){
        string out;char l[96];
        int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",src_vx[i],src_vy[i],src_vz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",src_fi[i]+1,src_fj[i]+1,src_fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    double keep_ratio;
         if(nv>500000) keep_ratio=0.002;
    else if(nv>100000) keep_ratio=0.005;
    else if(nv>10000)  keep_ratio=0.01;
    else if(nv>1000)   keep_ratio=0.03;
    else if(nv>100)    keep_ratio=0.15;
    else               keep_ratio=0.30;
    int target_v=max(4,(int)(nv*keep_ratio));

    // Initial quadrics from original mesh
    vector<Quadric> quadrics(nv);
    for(int i=0;i<nf;i++){
        V3 p0{src_vx[src_fi[i]],src_vy[src_fi[i]],src_vz[src_fi[i]]};
        V3 p1{src_vx[src_fj[i]],src_vy[src_fj[i]],src_vz[src_fj[i]]};
        V3 p2{src_vx[src_fk[i]],src_vy[src_fk[i]],src_vz[src_fk[i]]};
        V3 n=cross(p1-p0,p2-p0);float area2=len2(n);
        if(area2<1e-20f)continue;
        float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
        float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
        qPlane(quadrics[src_fi[i]],nx,ny,nz,nd,w);
        qPlane(quadrics[src_fj[i]],nx,ny,nz,nd,w);
        qPlane(quadrics[src_fk[i]],nx,ny,nz,nd,w);
    }

    // Working state
    vector<float> wx=src_vx,wy=src_vy,wz=src_vz;
    vector<int> fa=src_fi,fb=src_fj,fc=src_fk;
    vector<int> alive(nv,1),rep(nv);
    for(int i=0;i<nv;i++)rep[i]=i;
    auto find_rep=[&](int x)->int{while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}return x;};

    // Per-vertex data
    vector<vector<int>> vf_vec(nv);
    vector<unordered_set<int>> vf_set(nv);
    for(int i=0;i<nf;i++){
        vf_vec[src_fi[i]].push_back(i);vf_set[src_fi[i]].insert(i);
        vf_vec[src_fj[i]].push_back(i);vf_set[src_fj[i]].insert(i);
        vf_vec[src_fk[i]].push_back(i);vf_set[src_fk[i]].insert(i);
    }

    // Vertex normals (original surface)
    vector<V3> vn(nv,{0,0,0});
    for(int i=0;i<nf;i++){
        V3 p0{src_vx[src_fi[i]],src_vy[src_fi[i]],src_vz[src_fi[i]]};
        V3 p1{src_vx[src_fj[i]],src_vy[src_fj[i]],src_vz[src_fj[i]]};
        V3 p2{src_vx[src_fk[i]],src_vy[src_fk[i]],src_vz[src_fk[i]]};
        V3 n=cross(p1-p0,p2-p0);
        vn[src_fi[i]]=vn[src_fi[i]]+n;vn[src_fj[i]]=vn[src_fj[i]]+n;vn[src_fk[i]]=vn[src_fk[i]]+n;
    }
    for(int i=0;i<nv;i++)vn[i]=normalize(vn[i]);

    // Heap
    struct HE{float err;int a,b;};
    vector<HE> heap;heap.reserve(nf*2);
    unordered_set<uint64_t> in_heap;
    vector<float> best_error(nv,1e38f);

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

    for(int i=0;i<nf;i++){
        int v[3]={src_fi[i],src_fj[i],src_fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(unsigned)a<<32)|(unsigned)b;
            if(!in_heap.count(key)){in_heap.insert(key);
                Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
                best_error[a]=min(best_error[a],c.error);best_error[b]=min(best_error[b],c.error);
                heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),[](const HE& x,const HE& y){return x.err>y.err;});
            }
        }
    }

    vector<char> sf_mark(nf,0);
    vector<int> sf_vec,sn_vec,nb_vec;
    int cur_v=nv,iters=0;
    int max_iter=nv>500000?min(nv*50,80000000):min(nv*15,8000000);
    int rebuild_cnt=0,rebuild_every=max(2000,nv/8),total_rebuilds=0,max_rebuilds=40;

    auto rebuild_all=[&](){
        for(int i=0;i<nv;i++)if(alive[i])qClear(quadrics[i]);
        for(int i=0;i<nf;i++){
            int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
            if(ra==rb||rb==rc||ra==rc)continue;
            V3 p0{wx[ra],wy[ra],wz[ra]},p1{wx[rb],wy[rb],wz[rb]},p2{wx[rc],wy[rc],wz[rc]};
            V3 n=cross(p1-p0,p2-p0);float area2=len2(n);
            if(area2<1e-20f)continue;
            float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
            float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
            qPlane(quadrics[ra],nx,ny,nz,nd,w);qPlane(quadrics[rb],nx,ny,nz,nd,w);qPlane(quadrics[rc],nx,ny,nz,nd,w);
        }
        heap.clear();in_heap.clear();
        fill(best_error.begin(),best_error.end(),1e38f);
        for(int i=0;i<nf;i++){
            int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
            if(ra==rb||rb==rc||ra==rc)continue;
            push_edge(ra,rb);push_edge(rb,rc);push_edge(rc,ra);
        }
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

    // Tangent-plane project function
    auto project_to_tangent=[&](float px,float py,float pz,V3 normal,V3 anchor){
        // Project p onto the plane defined by normal passing through anchor
        V3 p{px,py,pz};
        V3 d=p-anchor;
        float dist=dot(d,normal);
        V3 proj=p-normal*dist;
        return proj;
    };

    while(cur_v>target_v&&!heap.empty()&&iters<max_iter){
        iters++;
        pop_heap(heap.begin(),heap.end(),[](const HE& x,const HE& y){return x.err>y.err;});
        HE top=heap.back();heap.pop_back();
        int r0=find_rep(top.a),r1=find_rep(top.b);
        if(r0==r1||!alive[r0]||!alive[r1])continue;
        if(top.err>best_error[r0]&&top.err>best_error[r1])continue;
        if(r0>r1)swap(r0,r1);

        sf_vec.clear();
        const auto&vfs0=vf_set[r0],&vfs1=vf_set[r1];
        if(vf_vec[r0].size()<vf_vec[r1].size())
            for(int fi:vf_vec[r0])if(vfs1.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        else
            for(int fi:vf_vec[r1])if(vfs0.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        sn_vec.clear();
        for(int fi:sf_vec){
            int v[3]={fa[fi],fb[fi],fc[fi]};
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r!=r0&&r!=r1)sn_vec.push_back(r);}
        }
        sort(sn_vec.begin(),sn_vec.end());sn_vec.erase(unique(sn_vec.begin(),sn_vec.end()),sn_vec.end());
        if((int)sn_vec.size()!=(int)sf_vec.size()){for(int fi:sf_vec)sf_mark[fi]=0;continue;}

        Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);

        V3 mid{(wx[r0]+wx[r1])*0.5f,(wy[r0]+wy[r1])*0.5f,(wz[r0]+wz[r1])*0.5f};
        V3 normal=normalize(vn[r0]+vn[r1]);

        float tx=c.tx,ty=c.ty,tz=c.tz;
        bool flips=true;

        // Try 1: QEM position projected to tangent plane
        V3 tp=project_to_tangent(tx,ty,tz,normal,mid);
        if(!check_flips(r0,r1,tp.x,tp.y,tp.z)){tx=tp.x;ty=tp.y;tz=tp.z;flips=false;}

        // Try 2-8: Interpolate between tangent-projected and midpoint
        if(flips){
            for(float t=0.85f;t>=0.05f;t-=0.15f){
                float sx=tp.x*t+mid.x*(1-t),sy=tp.y*t+mid.y*(1-t),sz=tp.z*t+mid.z*(1-t);
                if(!check_flips(r0,r1,sx,sy,sz)){tx=sx;ty=sy;tz=sz;flips=false;break;}
            }
        }
        // Try 9: Pure midpoint
        if(flips){if(!check_flips(r0,r1,mid.x,mid.y,mid.z)){tx=mid.x;ty=mid.y;tz=mid.z;flips=false;}}
        // Try 10: v0 position
        if(flips){if(!check_flips(r0,r1,wx[r0],wy[r0],wz[r0])){tx=wx[r0];ty=wy[r0];tz=wz[r0];flips=false;}}
        // Try 11: v1 position
        if(flips){if(!check_flips(r0,r1,wx[r1],wy[r1],wz[r1])){tx=wx[r1];ty=wy[r1];tz=wz[r1];flips=false;}}

        if(flips){for(int fi:sf_vec)sf_mark[fi]=0;continue;}

        wx[r0]=tx;wy[r0]=ty;wz[r0]=tz;
        qAdd(quadrics[r0],quadrics[r1]);alive[r1]=0;rep[r1]=r0;

        // Update normals
        vn[r0]=normalize(vn[r0]+vn[r1]);
        vn[r1]={0,0,0};

        vector<int> r1f=vf_vec[r1];
        for(int fi:r1f){
            if(fa[fi]==r1)fa[fi]=r0;if(fb[fi]==r1)fb[fi]=r0;if(fc[fi]==r1)fc[fi]=r0;
            vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);vf_set[r1].erase(fi);
        }
        vf_vec[r1].clear();
        vector<int> r0f=vf_vec[r0];vf_vec[r0].clear();vf_set[r0].clear();
        for(int fi:r0f){
            int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra==rb||rb==rc||ra==rc)continue;
            vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);
        }
        nb_vec.clear();
        for(int fi:vf_vec[r0]){
            int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra!=r0)nb_vec.push_back(ra);if(rb!=r0)nb_vec.push_back(rb);if(rc!=r0)nb_vec.push_back(rc);
        }
        sort(nb_vec.begin(),nb_vec.end());nb_vec.erase(unique(nb_vec.begin(),nb_vec.end()),nb_vec.end());
        for(int x:nb_vec){int a=r0,b=x;if(a>b)swap(a,b);in_heap.erase(((uint64_t)(unsigned)a<<32)|(unsigned)b);}
        for(int x:nb_vec)push_edge(r0,x);
        for(int fi:sf_vec)sf_mark[fi]=0;
        cur_v--;
        if(++rebuild_cnt>=rebuild_every&&cur_v>target_v&&total_rebuilds<max_rebuilds){
            rebuild_cnt=0;total_rebuilds++;rebuild_all();
        }
    }

    vector<int> nid(nv,-1);
    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    for(int i=0;i<nv;i++){int r=find_rep(i);if(alive[r]&&nid[r]<0){nid[r]=(int)ovx.size();ovx.push_back(wx[r]);ovy.push_back(wy[r]);ovz.push_back(wz[r]);}}
    struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_set<uint64_t,PHash> seen_f;
    for(int i=0;i<nf;i++){
        int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
        int na=nid[ra],nb2=nid[rb],nc=nid[rc];
        if(na<0||nb2<0||nc<0||na==nb2||nb2==nc||na==nc)continue;
        int mn=min({na,nb2,nc}),mx=max({na,nb2,nc}),md=na+nb2+nc-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(seen_f.count(key))continue;seen_f.insert(key);
        ofi.push_back(na);ofj.push_back(nb2);ofk.push_back(nc);
    }

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
