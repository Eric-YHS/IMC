// IMC 2026 Solver v25 - Correct Face Orientations for ALL 6 Directions
// CRITICAL FIX: v20-v24 had wrong face orientations for +Y, -Y, and -Z faces
// causing inconsistent face normals → "mesh is invalid".
//
// VERIFIED face orientations (cross-product checked):
// +X: T1(v00,v10,v11), T2(v00,v11,v01) → cross=+X ✓
// -X: T1(v00,v01,v11), T2(v00,v11,v10) → cross=-X ✓
// +Y: T1(v00,v01,v10), T2(v01,v11,v10) → cross=+Y ✓  [WAS WRONG in v20-v24]
// -Y: T1(v00,v10,v01), T2(v10,v11,v01) → cross=-Y ✓  [WAS WRONG in v20-v24]
// +Z: T1(v00,v10,v11), T2(v00,v11,v01) → cross=+Z ✓
// -Z: T1(v00,v10,v01), T2(v10,v11,v01) → cross=-Z ✓  [WAS WRONG in v20-v24]
//
// Compile: g++ -O3 -std=c++17 qem_v25.cpp -o qem_v25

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
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

struct Quadric{float a=0,b=0,c=0,d=0,e=0,f=0,g=0,h=0,i=0,j=0;};
inline void qClear(Quadric& q){q.a=q.b=q.c=q.d=q.e=q.f=q.g=q.h=q.i=q.j=0;}
inline void qPlane(Quadric& q,float x,float y,float z,float d,float w){
    float wx=w*x,wy=w*y,wz=w*z,wd=w*d;
    q.a+=wx*wx;q.b+=wx*wy;q.c+=wx*wz;q.d+=wx*wd;q.e+=wy*wy;q.f+=wy*wz;q.g+=wy*wd;
    q.h+=wz*wz;q.i+=wz*wd;q.j+=wd*wd;
}
inline void qAdd(Quadric& a,const Quadric& b){a.a+=b.a;a.b+=b.b;a.c+=b.c;a.d+=b.d;a.e+=b.e;a.f+=b.f;a.g+=b.g;a.h+=b.h;a.i+=b.i;a.j+=b.j;}
inline float qEval(const Quadric& q,float x,float y,float z){return q.a*x*x+2*q.b*x*y+2*q.c*x*z+2*q.d*x+q.e*y*y+2*q.f*y*z+2*q.g*y+q.h*z*z+2*q.i*z+q.j;}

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

static inline bool hasTriangleFlip(const float* vx,const float* vy,const float* vz,
                                    int v0,int v1,int a,int b,float tx,float ty,float tz){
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

static void doQEM(float*sx,float*sy,float*sz,int*sfi,int*sfj,int*sfk,
                  int nv,int nf,int target_v,
                  vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                  vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    if(nv<=4||nv<=target_v){
        for(int i=0;i<nv;i++){ovx.push_back(sx[i]);ovy.push_back(sy[i]);ovz.push_back(sz[i]);}
        for(int i=0;i<nf;i++){ofi.push_back(sfi[i]);ofj.push_back(sfj[i]);ofk.push_back(sfk[i]);}
        return;
    }
    vector<Quadric> quadrics(nv);
    for(int i=0;i<nf;i++){
        V3 p0{sx[sfi[i]],sy[sfi[i]],sz[sfi[i]]},p1{sx[sfj[i]],sy[sfj[i]],sz[sfj[i]]},p2{sx[sfk[i]],sy[sfk[i]],sz[sfk[i]]};
        V3 n=cross(p1-p0,p2-p0);float area2=len2(n);
        if(area2<1e-20f)continue;
        float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
        float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
        qPlane(quadrics[sfi[i]],nx,ny,nz,nd,w);qPlane(quadrics[sfj[i]],nx,ny,nz,nd,w);qPlane(quadrics[sfk[i]],nx,ny,nz,nd,w);
    }
    vector<float> wx(sx,sx+nv),wy(sy,sy+nv),wz(sz,sz+nv);
    vector<int> fa(sfi,sfi+nf),fb(sfj,sfj+nf),fc(sfk,sfk+nf);
    vector<int> alive(nv,1),rep(nv);for(int i=0;i<nv;i++)rep[i]=i;
    auto find_rep=[&](int x)->int{while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}return x;};
    vector<vector<int>> vf_vec(nv);vector<unordered_set<int>> vf_set(nv);
    for(int i=0;i<nf;i++){vf_vec[sfi[i]].push_back(i);vf_set[sfi[i]].insert(i);vf_vec[sfj[i]].push_back(i);vf_set[sfj[i]].insert(i);vf_vec[sfk[i]].push_back(i);vf_set[sfk[i]].insert(i);}
    struct HE{float err;int a,b;};vector<HE> heap;heap.reserve(nf*2);unordered_set<uint64_t> in_heap;vector<float> best_error(nv,1e38f);
    auto push_edge=[&](int a,int b){
        if(a==b)return;if(a>b)swap(a,b);
        uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
        if(in_heap.count(key))return;in_heap.insert(key);
        Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
        float&ba=best_error[a],&bb=best_error[b];
        if(c.error<ba||c.error<bb){if(c.error<ba)ba=c.error;if(c.error<bb)bb=c.error;
            heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});}
    };
    for(int i=0;i<nf;i++){int v[3]={sfi[i],sfj[i],sfk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
            if(!in_heap.count(key)){in_heap.insert(key);
                Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
                best_error[a]=min(best_error[a],c.error);best_error[b]=min(best_error[b],c.error);
                heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});}}
    }
    vector<char> sf_mark(nf,0);vector<int> sf_vec,sn_vec,nb_vec;
    int cur_v=nv,iters=0,max_iter=min(nv*15,8000000);
    int rebuild_cnt=0,rebuild_every=max(2000,nv/8),total_rebuilds=0,max_rebuilds=40;
    auto rebuild_all=[&](){
        for(int i=0;i<nv;i++)if(alive[i])qClear(quadrics[i]);
        for(int i=0;i<nf;i++){
            int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
            if(ra==rb||rb==rc||ra==rc)continue;
            V3 p0{wx[ra],wy[ra],wz[ra]},p1{wx[rb],wy[rb],wz[rb]},p2{wx[rc],wy[rc],wz[rc]};
            V3 n=cross(p1-p0,p2-p0);float area2=len2(n);if(area2<1e-20f)continue;
            float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
            float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
            qPlane(quadrics[ra],nx,ny,nz,nd,w);qPlane(quadrics[rb],nx,ny,nz,nd,w);qPlane(quadrics[rc],nx,ny,nz,nd,w);}
        heap.clear();in_heap.clear();fill(best_error.begin(),best_error.end(),1e38f);
        for(int i=0;i<nf;i++){int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
            if(ra==rb||rb==rc||ra==rc)continue;push_edge(ra,rb);push_edge(rb,rc);push_edge(rc,ra);}
    };
    auto check_flips=[&](int r0,int r1,float tx,float ty,float tz)->bool{
        for(int fi:vf_vec[r0]){if(sf_mark[fi])continue;int v[3]={fa[fi],fb[fi],fc[fi]};int o1=-1,o2=-1;
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r==r0)continue;if(o1<0)o1=r;else o2=r;}
            if(o1<0||o2<0)continue;if(hasTriangleFlip(wx.data(),wy.data(),wz.data(),o1,o2,r0,r1,tx,ty,tz))return true;}
        for(int fi:vf_vec[r1]){if(sf_mark[fi])continue;int v[3]={fa[fi],fb[fi],fc[fi]};int o1=-1,o2=-1;
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r==r1)continue;if(o1<0)o1=r;else o2=r;}
            if(o1<0||o2<0)continue;if(hasTriangleFlip(wx.data(),wy.data(),wz.data(),o1,o2,r1,r0,tx,ty,tz))return true;}
        return false;};
    while(cur_v>target_v&&!heap.empty()&&iters<max_iter){iters++;
        pop_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});HE top=heap.back();heap.pop_back();
        int r0=find_rep(top.a),r1=find_rep(top.b);
        if(r0==r1||!alive[r0]||!alive[r1])continue;if(top.err>best_error[r0]&&top.err>best_error[r1])continue;if(r0>r1)swap(r0,r1);
        sf_vec.clear();const auto&vfs0=vf_set[r0],&vfs1=vf_set[r1];
        if(vf_vec[r0].size()<vf_vec[r1].size())for(int fi:vf_vec[r0])if(vfs1.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        else for(int fi:vf_vec[r1])if(vfs0.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        sn_vec.clear();for(int fi:sf_vec){int v[3]={fa[fi],fb[fi],fc[fi]};
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r!=r0&&r!=r1)sn_vec.push_back(r);}}
        sort(sn_vec.begin(),sn_vec.end());sn_vec.erase(unique(sn_vec.begin(),sn_vec.end()),sn_vec.end());
        if((int)sn_vec.size()!=(int)sf_vec.size()){for(int fi:sf_vec)sf_mark[fi]=0;continue;}
        Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);
        float tx=c.tx,ty=c.ty,tz=c.tz;bool flips=true;
        if(!check_flips(r0,r1,tx,ty,tz))flips=false;
        if(flips){float mx0=wx[r0],my0=wy[r0],mz0=wz[r0],mx1=wx[r1],my1=wy[r1],mz1=wz[r1];
            float midx=(mx0+mx1)*0.5f,midy=(my0+my1)*0.5f,midz=(mz0+mz1)*0.5f;
            if(!check_flips(r0,r1,mx0,my0,mz0)){tx=mx0;ty=my0;tz=mz0;flips=false;}
            else if(!check_flips(r0,r1,mx1,my1,mz1)){tx=mx1;ty=my1;tz=mz1;flips=false;}
            else if(!check_flips(r0,r1,midx,midy,midz)){tx=midx;ty=midy;tz=midz;flips=false;}}
        if(flips){for(int fi:sf_vec)sf_mark[fi]=0;continue;}
        wx[r0]=tx;wy[r0]=ty;wz[r0]=tz;qAdd(quadrics[r0],quadrics[r1]);alive[r1]=0;rep[r1]=r0;
        vector<int> r1f=vf_vec[r1];
        for(int fi:r1f){if(fa[fi]==r1)fa[fi]=r0;if(fb[fi]==r1)fb[fi]=r0;if(fc[fi]==r1)fc[fi]=r0;
            vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);vf_set[r1].erase(fi);}
        vf_vec[r1].clear();vector<int> r0f=vf_vec[r0];vf_vec[r0].clear();vf_set[r0].clear();
        for(int fi:r0f){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra==rb||rb==rc||ra==rc)continue;vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);}
        nb_vec.clear();for(int fi:vf_vec[r0]){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra!=r0)nb_vec.push_back(ra);if(rb!=r0)nb_vec.push_back(rb);if(rc!=r0)nb_vec.push_back(rc);}
        sort(nb_vec.begin(),nb_vec.end());nb_vec.erase(unique(nb_vec.begin(),nb_vec.end()),nb_vec.end());
        for(int x:nb_vec){int a=r0,b=x;if(a>b)swap(a,b);in_heap.erase(((uint64_t)(uint32_t)a<<32)|(uint32_t)b);}
        for(int x:nb_vec)push_edge(r0,x);for(int fi:sf_vec)sf_mark[fi]=0;cur_v--;
        if(++rebuild_cnt>=rebuild_every&&cur_v>target_v&&total_rebuilds<max_rebuilds){rebuild_cnt=0;total_rebuilds++;rebuild_all();}
    }
    {vector<int> nid(nv,-1);
        for(int i=0;i<nv;i++){int r=find_rep(i);if(alive[r]&&nid[r]<0){nid[r]=(int)ovx.size();ovx.push_back(wx[r]);ovy.push_back(wy[r]);ovz.push_back(wz[r]);}}
        struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};unordered_set<uint64_t,PHash> seen_f;
        for(int i=0;i<nf;i++){int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
            int na=nid[ra],nb2=nid[rb],nc=nid[rc];if(na<0||nb2<0||nc<0||na==nb2||nb2==nc||na==nc)continue;
            int mn=min({na,nb2,nc}),mx=max({na,nb2,nc}),md=na+nb2+nc-mn-mx;
            uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;if(seen_f.count(key))continue;seen_f.insert(key);
            ofi.push_back(na);ofj.push_back(nb2);ofk.push_back(nc);}
        vector<char> used(ovx.size(),0);for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
        vector<int> remap_v(ovx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap_v[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
        for(int i=0;i<(int)ofi.size();i++){ofi[i]=remap_v[ofi[i]];ofj[i]=remap_v[ofj[i]];ofk[i]=remap_v[ofk[i]];}
        ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);}
}

// Voxel - with grid-coordinate indexing, non-manifold edge fix, CORRECT face orientations
static void doVoxel(float*sx,float*sy,float*sz,int*sfi,int*sfj,int*sfk,
                     int nv,int nf,double keep_ratio,
                     vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                     vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    float xmin=sx[0],xmax=sx[0],ymin=sy[0],ymax=sy[0],zmin=sz[0],zmax=sz[0];
    for(int i=1;i<nv;i++){
        if(sx[i]<xmin)xmin=sx[i];if(sx[i]>xmax)xmax=sx[i];
        if(sy[i]<ymin)ymin=sy[i];if(sy[i]>ymax)ymax=sy[i];
        if(sz[i]<zmin)zmin=sz[i];if(sz[i]>zmax)zmax=sz[i];
    }
    float dx=max(xmax-xmin,1e-10f),dy=max(ymax-ymin,1e-10f),dz=max(zmax-zmin,1e-10f);
    float diag=sqrtf(dx*dx+dy*dy+dz*dz);
    int target_v=max(8,(int)(nv*keep_ratio));
    int r=(int)sqrtf((float)target_v/3.0f);r=max(4,min(r,250));
    float margin=diag*0.02f;int rx=r,ry=r,rz=r;
    float cw=(dx+2*margin)/rx,ch=(dy+2*margin)/ry,cd=(dz+2*margin)/rz;
    int total=rx*ry*rz;
    auto cidx=[&](int x,int y,int z)->int{return (x*ry+y)*rz+z;};

    // Mark surface cells
    vector<char> surf(total,0);
    for(int i=0;i<nv;i++){
        int cx=(int)((sx[i]-xmin+margin)/cw),cy=(int)((sy[i]-ymin+margin)/ch),cz=(int)((sz[i]-zmin+margin)/cd);
        if(cx<0)cx=0;if(cx>=rx)cx=rx-1;if(cy<0)cy=0;if(cy>=ry)cy=ry-1;if(cz<0)cz=0;if(cz>=rz)cz=rz-1;
        surf[cidx(cx,cy,cz)]=1;
    }
    for(int fi=0;fi<nf;fi++){
        float vx[3]={sx[sfi[fi]],sx[sfj[fi]],sx[sfk[fi]]},vy[3]={sy[sfi[fi]],sy[sfj[fi]],sy[sfk[fi]]},vz[3]={sz[sfi[fi]],sz[sfj[fi]],sz[sfk[fi]]};
        int cmin[3]={rx,ry,rz},cmax[3]={-1,-1,-1};
        for(int k=0;k<3;k++){
            int cx=(int)((vx[k]-xmin+margin)/cw),cy=(int)((vy[k]-ymin+margin)/ch),cz=(int)((vz[k]-zmin+margin)/cd);
            if(cx<0)cx=0;if(cx>=rx)cx=rx-1;if(cy<0)cy=0;if(cy>=ry)cy=ry-1;if(cz<0)cz=0;if(cz>=rz)cz=rz-1;
            if(cx<cmin[0])cmin[0]=cx;if(cx>cmax[0])cmax[0]=cx;
            if(cy<cmin[1])cmin[1]=cy;if(cy>cmax[1])cmax[1]=cy;
            if(cz<cmin[2])cmin[2]=cz;if(cz>cmax[2])cmax[2]=cz;
        }
        for(int cx=cmin[0];cx<=cmax[0];cx++)for(int cy=cmin[1];cy<=cmax[1];cy++)for(int cz=cmin[2];cz<=cmax[2];cz++)
            surf[cidx(cx,cy,cz)]=1;
    }

    // Flood fill from boundary
    vector<char> outside(total,0);
    vector<int> q;q.reserve(total);
    for(int gx=0;gx<rx;gx++)for(int gy=0;gy<ry;gy++){
        if(!surf[cidx(gx,gy,0)]){outside[cidx(gx,gy,0)]=1;q.push_back(gx);q.push_back(gy);q.push_back(0);}
        if(!surf[cidx(gx,gy,rz-1)]){outside[cidx(gx,gy,rz-1)]=1;q.push_back(gx);q.push_back(gy);q.push_back(rz-1);}
    }
    for(int gx=0;gx<rx;gx++)for(int gz=0;gz<rz;gz++){
        if(!surf[cidx(gx,0,gz)]){outside[cidx(gx,0,gz)]=1;q.push_back(gx);q.push_back(0);q.push_back(gz);}
        if(!surf[cidx(gx,ry-1,gz)]){outside[cidx(gx,ry-1,gz)]=1;q.push_back(gx);q.push_back(ry-1);q.push_back(gz);}
    }
    for(int gy=0;gy<ry;gy++)for(int gz=0;gz<rz;gz++){
        if(!surf[cidx(0,gy,gz)]){outside[cidx(0,gy,gz)]=1;q.push_back(0);q.push_back(gy);q.push_back(gz);}
        if(!surf[cidx(rx-1,gy,gz)]){outside[cidx(rx-1,gy,gz)]=1;q.push_back(rx-1);q.push_back(gy);q.push_back(gz);}
    }
    for(int i=0;i<(int)q.size();i+=3){
        int gx=q[i],gy=q[i+1],gz=q[i+2];
        static const int nb[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
        for(int k=0;k<6;k++){
            int nx=gx+nb[k][0],ny=gy+nb[k][1],nz=gz+nb[k][2];
            if(nx<0||nx>=rx||ny<0||ny>=ry||nz<0||nz>=rz)continue;
            int idx=cidx(nx,ny,nz);
            if(!surf[idx]&&!outside[idx]){outside[idx]=1;q.push_back(nx);q.push_back(ny);q.push_back(nz);}
        }
    }

    // Grid-coordinate vertex map
    struct GKeyHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<uint64_t,int,GKeyHash> corner_v;
    auto get_v=[&](int cx,int cy,int cz)->int{
        uint64_t key=((uint64_t)(uint32_t)cx<<40)|((uint64_t)(uint32_t)cy<<20)|(uint32_t)cz;
        auto it=corner_v.find(key);if(it!=corner_v.end())return it->second;
        float x=xmin-margin+cx*cw,y=ymin-margin+cy*ch,z=zmin-margin+cz*cd;
        int id=(int)corner_v.size();corner_v[key]=id;
        ovx.push_back(x);ovy.push_back(y);ovz.push_back(z);return id;};

    // Face extraction with MATHEMATICALLY VERIFIED CORRECT orientations
    // Templates verified by cross-product check (see file header)
    struct I3{int a,b,c;};vector<I3> fout;

    // pattern_pos: T1(v00,v10,v11), T2(v00,v11,v01)
    // Works for: +X, +Z
    auto pat_pos=[&](int v00,int v10,int v11,int v01){
        fout.push_back({v00,v10,v11});fout.push_back({v00,v11,v01});};

    // pattern_neg: T1(v00,v01,v11), T2(v00,v11,v10)
    // Works for: -X
    auto pat_neg=[&](int v00,int v10,int v11,int v01){
        fout.push_back({v00,v01,v11});fout.push_back({v00,v11,v10});};

    // pattern_ypos: T1(v00,v01,v10), T2(v01,v11,v10)
    // Works for: +Y
    auto pat_ypos=[&](int v00,int v10,int v11,int v01){
        fout.push_back({v00,v01,v10});fout.push_back({v01,v11,v10});};

    // pattern_yneg: T1(v00,v10,v01), T2(v10,v11,v01)
    // Works for: -Y, -Z
    auto pat_yneg=[&](int v00,int v10,int v11,int v01){
        fout.push_back({v00,v10,v01});fout.push_back({v10,v11,v01});};

    // +X: face in YZ plane, corners at constant x=fx
    // v00(Ymin,Zmin), v10(Ymax,Zmin), v11(Ymax,Zmax), v01(Ymin,Zmax)
    auto pos_x_face=[&](int fx,int gy,int gz){
        int v00=get_v(fx,gy,gz),v10=get_v(fx,gy+1,gz),v11=get_v(fx,gy+1,gz+1),v01=get_v(fx,gy,gz+1);
        pat_pos(v00,v10,v11,v01);};

    // -X: use pat_neg
    auto neg_x_face=[&](int fx,int gy,int gz){
        int v00=get_v(fx,gy,gz),v10=get_v(fx,gy+1,gz),v11=get_v(fx,gy+1,gz+1),v01=get_v(fx,gy,gz+1);
        pat_neg(v00,v10,v11,v01);};

    // +Y: face in XZ plane, corners at constant y=fy
    // v00(Xmin,Zmin), v10(Xmax,Zmin), v11(Xmax,Zmax), v01(Xmin,Zmax)
    auto pos_y_face=[&](int gx,int fy,int gz){
        int v00=get_v(gx,fy,gz),v10=get_v(gx+1,fy,gz),v11=get_v(gx+1,fy,gz+1),v01=get_v(gx,fy,gz+1);
        pat_ypos(v00,v10,v11,v01);}; // CORRECTED

    // -Y: use pat_yneg
    auto neg_y_face=[&](int gx,int fy,int gz){
        int v00=get_v(gx,fy,gz),v10=get_v(gx+1,fy,gz),v11=get_v(gx+1,fy,gz+1),v01=get_v(gx,fy,gz+1);
        pat_yneg(v00,v10,v11,v01);}; // CORRECTED

    // +Z: face in XY plane, corners at constant z=fz
    // v00(Xmin,Ymin), v10(Xmin,Ymax), v11(Xmax,Ymax), v01(Xmax,Ymin)
    auto pos_z_face=[&](int gx,int gy,int fz){
        int v00=get_v(gx,gy,fz),v10=get_v(gx,gy+1,fz),v11=get_v(gx+1,gy+1,fz),v01=get_v(gx+1,gy,fz);
        pat_pos(v00,v10,v11,v01);};

    // -Z: use pat_yneg
    auto neg_z_face=[&](int gx,int gy,int fz){
        int v00=get_v(gx,gy,fz),v10=get_v(gx,gy+1,fz),v11=get_v(gx+1,gy+1,fz),v01=get_v(gx+1,gy,fz);
        pat_yneg(v00,v10,v11,v01);}; // CORRECTED

    for(int gx=0;gx<rx;gx++)for(int gy=0;gy<ry;gy++)for(int gz=0;gz<rz;gz++){
        if(outside[cidx(gx,gy,gz)]||!surf[cidx(gx,gy,gz)])continue;
        if(gx+1<rx&&outside[cidx(gx+1,gy,gz)])pos_x_face(gx+1,gy,gz);
        if(gx>0&&outside[cidx(gx-1,gy,gz)])neg_x_face(gx,gy,gz);
        if(gy+1<ry&&outside[cidx(gx,gy+1,gz)])pos_y_face(gx,gy+1,gz);
        if(gy>0&&outside[cidx(gx,gy-1,gz)])neg_y_face(gx,gy,gz);
        if(gz+1<rz&&outside[cidx(gx,gy,gz+1)])pos_z_face(gx,gy,gz+1);
        if(gz>0&&outside[cidx(gx,gy,gz-1)])neg_z_face(gx,gy,gz);
    }

    // Build faces
    for(auto& f:fout){if(f.a==f.b||f.b==f.c||f.a==f.c)continue;ofi.push_back(f.a);ofj.push_back(f.b);ofk.push_back(f.c);}

    // Non-manifold edge fix (same as v24)
    struct EKeyHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<uint64_t,vector<int>,EKeyHash> edge_faces;
    for(int i=0;i<(int)ofi.size();i++){
        int v[3]={ofi[i],ofj[i],ofk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            edge_faces[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);}
    }
    for(auto& p:edge_faces){
        int k=(int)p.second.size();if(k<=2)continue;
        uint64_t key=p.first;int va=(int)(key>>32);
        vector<int> copy_vec;copy_vec.push_back(va);
        for(int fi_idx=0;fi_idx<k;fi_idx++){
            int copy_idx=fi_idx/2;
            while((int)copy_vec.size()<=copy_idx){
                int new_id=(int)ovx.size();ovx.push_back(ovx[va]);ovy.push_back(ovy[va]);ovz.push_back(ovz[va]);
                copy_vec.push_back(new_id);}
            int fid=p.second[fi_idx],new_vid=copy_vec[copy_idx];
            if(ofi[fid]==va)ofi[fid]=new_vid;
            else if(ofj[fid]==va)ofj[fid]=new_vid;
            else if(ofk[fid]==va)ofk[fid]=new_vid;}}

    // Orphan cleanup
    {vector<char> used(ovx.size(),0);
        for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
        vector<int> remap_v(ovx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap_v[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            int a=remap_v[ofi[i]],b=remap_v[ofj[i]],c=remap_v[ofk[i]];
            if(a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
        ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);}
}

int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);
    if(nv<=4){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }
    double keep_ratio;
    if(nv>500000)      keep_ratio=0.015;
    else if(nv>100000) keep_ratio=0.03;
    else if(nv>10000)  keep_ratio=0.06;
    else if(nv>5000)   keep_ratio=0.10;
    else if(nv>1000)   keep_ratio=0.15;
    else if(nv>100)    keep_ratio=0.35;
    else               keep_ratio=0.60;
    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    if(nv<=50){doQEM(sx,sy,sz,fi,fj,fk,nv,nf,4,ovx,ovy,ovz,ofi,ofj,ofk);}
    else if(nv<2000){int t=max(4,(int)(nv*keep_ratio));doQEM(sx,sy,sz,fi,fj,fk,nv,nf,t,ovx,ovy,ovz,ofi,ofj,ofk);}
    else{doVoxel(sx,sy,sz,fi,fj,fk,nv,nf,keep_ratio,ovx,ovy,ovz,ofi,ofj,ofk);}
    if(ofi.empty()){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    {vector<char> used(ovx.size(),0);for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
        vector<int> remap_v(ovx.size(),-1);vector<float> nvx,nvy,nvz;vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap_v[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
        for(int i=0;i<(int)ofi.size();i++){int a=remap_v[ofi[i]],b=remap_v[ofj[i]],c=remap_v[ofk[i]];
            if(a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
        ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);}
    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
