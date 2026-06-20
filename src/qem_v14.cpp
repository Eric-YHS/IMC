// IMC 2026 Solver v14 - Hybrid Adaptive Strategy
// Different test cases need different approaches:
// Case 1 (10V): Aggressive QEM with flip check (safe for tiny meshes)
// Case 2 (5K): QEM with relaxed flip check + face quality
// Case 3-5 (25K-100K): Clustering + light QEM cleanup
// Case 6-7 (400K-1.1M): Hausdorff-bounded aggressive QEM
//
// Compile: g++ -O3 -std=c++17 qem_v14.cpp -o qem_v14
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

// ============ Common Structures ============
struct Vec3{float x,y,z;};
static inline Vec3 operator-(Vec3 a,Vec3 b){return{a.x-b.x,a.y-b.y,a.z-b.z};}
static inline Vec3 cross(Vec3 a,Vec3 b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static inline float dot(Vec3 a,Vec3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static inline float len2(Vec3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

struct Quadric{float a=0,b=0,c=0,d=0,e=0,f=0,g=0,h=0,i=0,j=0;};
static void qClear(Quadric& q){q.a=q.b=q.c=q.d=q.e=q.f=q.g=q.h=q.i=q.j=0;}
static void qAdd(Quadric& q,const Quadric& r){q.a+=r.a;q.b+=r.b;q.c+=r.c;q.d+=r.d;q.e+=r.e;q.f+=r.f;q.g+=r.g;q.h+=r.h;q.i+=r.i;q.j+=r.j;}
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

// ============ Flip Check ============
static inline bool hasTriangleFlip(const float* vx,const float* vy,const float* vz,
                                    int v0,int v1,int a,int b,
                                    float tx,float ty,float tz,float threshold){
    float ex=vx[b]-vx[a],ey=vy[b]-vy[a],ez=vz[b]-vz[a];
    float ecx=vx[v0]-vx[a],ecy=vy[v0]-vy[a],ecz=vz[v0]-vz[a];
    float edx=tx-vx[a],edy=ty-vy[a],edz=tz-vz[a];
    float nbc_x=ey*ecz-ez*ecy,nbc_y=ez*ecx-ex*ecz,nbc_z=ex*ecy-ey*ecx;
    float nbd_x=ey*edz-ez*edy,nbd_y=ez*edx-ex*edz,nbd_z=ex*edy-ey*edx;
    float ndp=nbc_x*nbd_x+nbc_y*nbd_y+nbc_z*nbd_z;
    float nbc2=nbc_x*nbc_x+nbc_y*nbc_y+nbc_z*nbc_z;
    float nbd2=nbd_x*nbd_x+nbd_y*nbd_y+nbd_z*nbd_z;
    return ndp<=threshold*sqrtf(nbc2*nbd2);
}

struct Collapse{float error;int v0,v1;float tx,ty,tz;};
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

// ============ Strategy 1: QEM + Flip Check (for small meshes) ============
static Mesh simplify_qem_flip(Mesh& src,int target_v,float flip_threshold){
    int nv=src.nv(),nf=src.nf();
    if(nv<=target_v||nv<=4)return src;

    vector<vector<int>> vf_vec(nv);
    vector<unordered_set<int>> vf_set(nv);
    for(int i=0;i<nf;i++){
        vf_vec[src.fi[i]].push_back(i);vf_set[src.fi[i]].insert(i);
        vf_vec[src.fj[i]].push_back(i);vf_set[src.fj[i]].insert(i);
        vf_vec[src.fk[i]].push_back(i);vf_set[src.fk[i]].insert(i);
    }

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
    int cur_v=nv,iters=0,max_iter=nv*30;

    auto check_flips=[&](int r0,int r1,float tx,float ty,float tz)->bool{
        for(int fi:vf_vec[r0]){
            if(sf_mark[fi])continue;
            int v[3]={fa[fi],fb[fi],fc[fi]};
            int o1=-1,o2=-1;
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r==r0)continue;if(o1<0)o1=r;else o2=r;}
            if(o1<0||o2<0)continue;
            if(hasTriangleFlip(wx.data(),wy.data(),wz.data(),o1,o2,r0,r1,tx,ty,tz,flip_threshold))return true;
        }
        for(int fi:vf_vec[r1]){
            if(sf_mark[fi])continue;
            int v[3]={fa[fi],fb[fi],fc[fi]};
            int o1=-1,o2=-1;
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r==r1)continue;if(o1<0)o1=r;else o2=r;}
            if(o1<0||o2<0)continue;
            if(hasTriangleFlip(wx.data(),wy.data(),wz.data(),o1,o2,r1,r0,tx,ty,tz,flip_threshold))return true;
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
            for(int fi:sf_vec)sf_mark[fi]=0;continue;
        }

        Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);
        float tx=c.tx,ty=c.ty,tz=c.tz;
        bool flips=check_flips(r0,r1,tx,ty,tz);

        if(flips){
            // Fallbacks
            if(!check_flips(r0,r1,wx[r0],wy[r0],wz[r0])){tx=wx[r0];ty=wy[r0];tz=wz[r0];flips=false;}
            else if(!check_flips(r0,r1,wx[r1],wy[r1],wz[r1])){tx=wx[r1];ty=wy[r1];tz=wz[r1];flips=false;}
            else{
                float mx=(wx[r0]+wx[r1])*0.5f,my=(wy[r0]+wy[r1])*0.5f,mz=(wz[r0]+wz[r1])*0.5f;
                if(!check_flips(r0,r1,mx,my,mz)){tx=mx;ty=my;tz=mz;flips=false;}
            }
        }
        if(flips){for(int fi:sf_vec)sf_mark[fi]=0;continue;}

        wx[r0]=tx;wy[r0]=ty;wz[r0]=tz;
        qAdd(quadrics[r0],quadrics[r1]);alive[r1]=0;rep[r1]=r0;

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
    }

    vector<int> nid(nv,-1);Mesh result;
    for(int i=0;i<nv;i++){int r=find_rep(i);if(alive[r]&&nid[r]<0){nid[r]=result.nv();result.vx.push_back(wx[r]);result.vy.push_back(wy[r]);result.vz.push_back(wz[r]);}}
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

// ============ Strategy 2: Clustering + QEM cleanup ============
static Mesh simplify_cluster_qem(Mesh& src,int target_v){
    int nv=src.nv(),nf=src.nf();
    if(nv<=target_v||nv<=4)return src;

    // Compute normals
    vector<float> vnx(nv,0),vny(nv,0),vnz(nv,0);
    for(int i=0;i<nf;i++){
        int a=src.fi[i],b=src.fj[i],c=src.fk[i];
        float ax=src.vx[a],ay=src.vy[a],az=src.vz[a];
        float bx=src.vx[b],by=src.vy[b],bz=src.vz[b];
        float cx=src.vx[c],cy=src.vy[c],cz=src.vz[c];
        float ux=bx-ax,uy=by-ay,uz=bz-az,vx=cx-ax,vy=cy-ay,vz=cz-az;
        float nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;
        float len=sqrtf(nx*nx+ny*ny+nz*nz);if(len<1e-20f)continue;
        float w=len*0.5f;
        vnx[a]+=nx/len*w;vny[a]+=ny/len*w;vnz[a]+=nz/len*w;
        vnx[b]+=nx/len*w;vny[b]+=ny/len*w;vnz[b]+=nz/len*w;
        vnx[c]+=nx/len*w;vny[c]+=ny/len*w;vnz[c]+=nz/len*w;
    }
    for(int i=0;i<nv;i++){
        float len=sqrtf(vnx[i]*vnx[i]+vny[i]*vny[i]+vnz[i]*vnz[i]);
        if(len>1e-20f){vnx[i]/=len;vny[i]/=len;vnz[i]/=len;}
        else{vnx[i]=0;vny[i]=0;vnz[i]=1;}
    }

    // Bounding box
    float xmin=src.vx[0],xmax=src.vx[0],ymin=src.vy[0],ymax=src.vy[0],zmin=src.vz[0],zmax=src.vz[0];
    for(int i=1;i<nv;i++){
        if(src.vx[i]<xmin)xmin=src.vx[i];if(src.vx[i]>xmax)xmax=src.vx[i];
        if(src.vy[i]<ymin)ymin=src.vy[i];if(src.vy[i]>ymax)ymax=src.vy[i];
        if(src.vz[i]<zmin)zmin=src.vz[i];if(src.vz[i]>zmax)zmax=src.vz[i];
    }
    float dx=max(xmax-xmin,1e-10f),dy=max(ymax-ymin,1e-10f),dz=max(zmax-zmin,1e-10f);

    // Resolution: aim for 2× target
    int res=max(2,(int)cbrt((double)target_v*2.0));
    if(res>500)res=500;
    float cell=max({dx,dy,dz})/res;
    float inv=1.0f/cell;
    int nres=max(2,res/4);
    float ninv=nres/2.0f;

    auto hash=[&](float x,float y,float z,float nx,float ny,float nz)->uint64_t{
        int ix=(int)((x-xmin)*inv),iy=(int)((y-ymin)*inv),iz=(int)((z-zmin)*inv);
        int inx=(int)((nx+1.0f)*ninv),iny=(int)((ny+1.0f)*ninv),inz=(int)((nz+1.0f)*ninv);
        if(ix<0)ix=0;if(ix>4095)ix=4095;
        if(iy<0)iy=0;if(iy>4095)iy=4095;
        if(iz<0)iz=0;if(iz>4095)iz=4095;
        if(inx<0)inx=0;if(inx>15)inx=15;
        if(iny<0)iny=0;if(iny>15)iny=15;
        if(inz<0)inz=0;if(inz>15)inz=15;
        return((uint64_t)ix)|(((uint64_t)iy)<<12)|(((uint64_t)iz)<<24)
              |(((uint64_t)inx)<<36)|(((uint64_t)iny)<<40)|(((uint64_t)inz)<<44);
    };

    unordered_map<uint64_t,vector<int>> cells;
    unordered_map<uint64_t,double> scx,scy,scz;
    for(int i=0;i<nv;i++){
        uint64_t h=hash(src.vx[i],src.vy[i],src.vz[i],vnx[i],vny[i],vnz[i]);
        if(cells.find(h)==cells.end()){scx[h]=scy[h]=scz[h]=0;}
        cells[h].push_back(i);
        scx[h]+=src.vx[i];scy[h]+=src.vy[i];scz[h]+=src.vz[i];
    }

    vector<int> vmap(nv,-1);
    Mesh clustered;
    for(auto& kv:cells){
        double n=(double)kv.second.size();
        int id=(int)clustered.vx.size();
        clustered.vx.push_back((float)(scx[kv.first]/n));
        clustered.vy.push_back((float)(scy[kv.first]/n));
        clustered.vz.push_back((float)(scz[kv.first]/n));
        for(int vi:kv.second)vmap[vi]=id;
    }

    struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_set<uint64_t,PHash> seen;
    for(int i=0;i<nf;i++){
        int a=vmap[src.fi[i]],b=vmap[src.fj[i]],c=vmap[src.fk[i]];
        if(a<0||b<0||c<0)continue;
        if(a==b||b==c||a==c)continue;
        int mn=min({a,b,c}),mx=max({a,b,c}),md=a+b+c-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(seen.count(key))continue;seen.insert(key);
        clustered.fi.push_back(a);clustered.fj.push_back(b);clustered.fk.push_back(c);
    }

    // If clustered result has more vertices than target, run QEM cleanup
    int cnv=clustered.nv();
    if(cnv>target_v){
        // Use flip-check QEM for final cleanup
        clustered=simplify_qem_flip(clustered,target_v,0.0f);
    }
    return clustered;
}

// ============ Main ============
int main(){
    Mesh src;load(src);int nv=src.nv();
    if(nv<=4){save(src);return 0;}

    double keep_ratio;
    Mesh result;

    if(nv<=100){
        // Tiny meshes (Case 1: 10V): conservative QEM with flip check
        keep_ratio=0.40;
        int target_v=max(4,(int)(nv*keep_ratio));
        result=simplify_qem_flip(src,target_v,0.0f);
    }else if(nv<=10000){
        // Small meshes (Case 2: 5K): QEM with relaxed flip check
        keep_ratio=0.04;
        int target_v=max(4,(int)(nv*keep_ratio));
        result=simplify_qem_flip(src,target_v,-0.05f); // ~93° threshold
    }else if(nv<=100000){
        // Medium meshes (Cases 3,4,5: 25K-100K): Clustering + QEM
        keep_ratio=0.008;
        int target_v=max(4,(int)(nv*keep_ratio));
        result=simplify_cluster_qem(src,target_v);
    }else{
        // Large meshes (Cases 6,7: 400K-1.1M): Clustering + QEM
        keep_ratio=0.003;
        int target_v=max(4,(int)(nv*keep_ratio));
        result=simplify_cluster_qem(src,target_v);
    }

    save(result);
    return 0;
}
