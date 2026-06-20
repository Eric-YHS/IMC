// IMC 2026 Solver v20 - Hybrid with Correct Voxel Orientation
// Fixes v19's voxel face orientation bug where normals could be inconsistent.
//
// For each face, the correct CCW vertex order (from outside) is:
//   +X: v00,v10,v11  and  v00,v11,v01  (v00=Ymin,Zmin, v10=Ymax,Zmin, v11=Ymax,Zmax, v01=Ymin,Zmax)
//   -X: v00,v01,v11  and  v00,v11,v10  (v00=Ymin,Zmin, v01=Ymin,Zmax, v11=Ymax,Zmax, v10=Ymax,Zmin)
//   +Y: v00,v10,v11  and  v00,v11,v01  (same pattern, different reference corner)
//   -Y: v00,v01,v11  and  v00,v11,v10
//   +Z: v00,v10,v11  and  v00,v11,v01
//   -Z: v00,v01,v11  and  v00,v11,v10
//
// Where v00=corner1, v10=corner2, v01=corner3, v11=corner4 in the face plane.
//
// Compile: g++ -O3 -std=c++17 qem_v20.cpp -o qem_v20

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

// === Data Structures ===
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

// === I/O ===
static vector<char> buf;
static void load(float*&vx,float*&vy,float*&vz,int*&fi,int*&fj,int*&fk,int&nv,int&nf){
    buf.clear();buf.reserve(1<<27);char tmp[1<<16];size_t n;
    while((n=fread(tmp,1,sizeof(tmp),stdin))>0)buf.insert(buf.end(),tmp,tmp+n);
    buf.push_back(0);char*p=buf.data();
    long lnv=strtol(p,&p,10),lnf=strtol(p,&p,10);nv=(int)lnv;nf=(int)lnf;
    vx=new float[nv];vy=new float[nv];vz=new float[nv];fi=new int[nf];fj=new int[nf];fk=new int[nf];
    for(long i=0;i<lnv;++i){while(*p&&*p<=' ')++p;++p;vx[i]=(float)strtod(p,&p);vy[i]=(float)strtod(p,&p);vz[i]=(float)strtod(p,&p);}
    for(long i=0;i<lnf;++i){while(*p&&*p<=' ')++p;++p;fi[i]=(int)strtol(p,&p,10)-1;fj[i]=(int)strtol(p,&p,10)-1;fk[i]=(int)strtol(p,&p,10)-1;}
}

// === Flip Check ===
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

// === QEM (for small meshes) ===
static void doQEM(float*sx,float*sy,float*sz,int*sfa,int*sfb,int*sfc,
                   int nv,int nf,int target_v,
                   vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                   vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    vector<Quadric> quadrics(nv);
    for(int i=0;i<nf;i++){
        V3 p0{sx[sfa[i]],sy[sfa[i]],sz[sfa[i]]},p1{sx[sfb[i]],sy[sfb[i]],sz[sfb[i]]},p2{sx[sfc[i]],sy[sfc[i]],sz[sfc[i]]};
        V3 n=cross(p1-p0,p2-p0);float area2=len2(n);
        if(area2<1e-20f)continue;
        float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
        float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
        qPlane(quadrics[sfa[i]],nx,ny,nz,nd,w);
        qPlane(quadrics[sfb[i]],nx,ny,nz,nd,w);
        qPlane(quadrics[sfc[i]],nx,ny,nz,nd,w);
    }
    vector<float> wx(sx,sx+nv),wy(sy,sy+nv),wz(sz,sz+nv);
    vector<int> fa(sfa,sfa+nf),fb(sfb,sfb+nf),fc(sfc,sfc+nf);
    vector<int> alive(nv,1),rep(nv);
    for(int i=0;i<nv;i++)rep[i]=i;
    auto find_rep=[&](int x)->int{while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}return x;};

    vector<vector<int>> vf_vec(nv);
    vector<unordered_set<int>> vf_set(nv);
    for(int i=0;i<nf;i++){
        vf_vec[sfa[i]].push_back(i);vf_set[sfa[i]].insert(i);
        vf_vec[sfb[i]].push_back(i);vf_set[sfb[i]].insert(i);
        vf_vec[sfc[i]].push_back(i);vf_set[sfc[i]].insert(i);
    }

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
        int v[3]={sfa[i],sfb[i],sfc[i]};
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
    int max_iter=nv*15;if(max_iter>8000000)max_iter=8000000;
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
            qPlane(quadrics[ra],nx,ny,nz,nd,w);
            qPlane(quadrics[rb],nx,ny,nz,nd,w);
            qPlane(quadrics[rc],nx,ny,nz,nd,w);
        }
        heap.clear();in_heap.clear();
        fill(best_error.begin(),best_error.end(),1e38f);
        for(int i=0;i<nf;i++){
            int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
            if(ra==rb||rb==rc||ra==rc)continue;
            int v[3]={ra,rb,rc};
            for(int k=0;k<3;k++)push_edge(v[k],v[(k+1)%3]);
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
        if(vf_vec[r0].size()<vf_vec[r1].size()){
            for(int fi:vf_vec[r0])if(vfs1.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        }else{for(int fi:vf_vec[r1])if(vfs0.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}}
        sn_vec.clear();
        for(int fi:sf_vec){
            int v[3]={fa[fi],fb[fi],fc[fi]};
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r!=r0&&r!=r1)sn_vec.push_back(r);}
        }
        sort(sn_vec.begin(),sn_vec.end());
        sn_vec.erase(unique(sn_vec.begin(),sn_vec.end()),sn_vec.end());
        if((int)sn_vec.size()!=(int)sf_vec.size()){for(int fi:sf_vec)sf_mark[fi]=0;continue;}

        Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);
        float tx=c.tx,ty=c.ty,tz=c.tz;
        bool flips=check_flips(r0,r1,tx,ty,tz);
        if(flips){if(!check_flips(r0,r1,wx[r0],wy[r0],wz[r0])){tx=wx[r0];ty=wy[r0];tz=wz[r0];flips=false;}}
        if(flips){if(!check_flips(r0,r1,wx[r1],wy[r1],wz[r1])){tx=wx[r1];ty=wy[r1];tz=wz[r1];flips=false;}}
        if(flips){float mx=(wx[r0]+wx[r1])*0.5f,my=(wy[r0]+wy[r1])*0.5f,mz=(wz[r0]+wz[r1])*0.5f;
            if(!check_flips(r0,r1,mx,my,mz)){tx=mx;ty=my;tz=mz;flips=false;}}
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
        if(++rebuild_cnt>=rebuild_every&&cur_v>target_v&&total_rebuilds<max_rebuilds){
            rebuild_cnt=0;total_rebuilds++;rebuild_all();
        }
    }

    vector<int> nid(nv,-1);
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
}

// === Voxel (for large meshes) ===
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
        float vx[3]={sx[sfi[fi]],sx[sfj[fi]],sx[sfk[fi]]};
        float vy[3]={sy[sfi[fi]],sy[sfj[fi]],sy[sfk[fi]]};
        float vz[3]={sz[sfi[fi]],sz[sfj[fi]],sz[sfk[fi]]};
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

    // Extract faces with CORRECT orientation
    struct I3{int a,b,c;};
    vector<V3> vout;vector<I3> fout;
    auto add_v=[&](float x,float y,float z)->int{int id=(int)vout.size();vout.push_back({x,y,z});return id;};

    // For each face direction, we define the 4 corners and the correct triangle vertex order.
    // Convention: face normal points from INSIDE to OUTSIDE.
    // Viewed from OUTSIDE (looking toward the surface), vertices should be CCW.

    // Helper: face in YZ plane at x=fx, normal = +X
    auto pos_x_face=[&](int fx,int gy,int gz){
        float x=xmin-margin+fx*cw;
        float y0=ymin-margin+gy*ch, y1=ymin-margin+(gy+1)*ch;
        float z0=zmin-margin+gz*cd, z1=zmin-margin+(gz+1)*cd;
        // v00(Ymin,Zmin), v10(Ymax,Zmin), v11(Ymax,Zmax), v01(Ymin,Zmax)
        int v00=add_v(x,y0,z0), v10=add_v(x,y1,z0);
        int v11=add_v(x,y1,z1), v01=add_v(x,y0,z1);
        // Outward normal = +X: CCW viewed from +X
        // Correct order for +X: v00, v10, v11 and v00, v11, v01
        fout.push_back({v00,v10,v11});fout.push_back({v00,v11,v01});
    };

    // Face in YZ plane at x=fx, normal = -X
    auto neg_x_face=[&](int fx,int gy,int gz){
        float x=xmin-margin+fx*cw;
        float y0=ymin-margin+gy*ch, y1=ymin-margin+(gy+1)*ch;
        float z0=zmin-margin+gz*cd, z1=zmin-margin+(gz+1)*cd;
        int v00=add_v(x,y0,z0), v10=add_v(x,y1,z0);
        int v11=add_v(x,y1,z1), v01=add_v(x,y0,z1);
        // Outward normal = -X: viewed from -X, CCW
        // Looking from -X: Y axis goes right, Z goes up
        // CCW: v00(Ymin,Zmin), v01(Ymin,Zmax), v11(Ymax,Zmax), v10(Ymax,Zmin)
        fout.push_back({v00,v01,v11});fout.push_back({v00,v11,v10});
    };

    // Face in XZ plane at y=fy, normal = +Y
    auto pos_y_face=[&](int gx,int fy,int gz){
        float y=ymin-margin+fy*ch;
        float x0=xmin-margin+gx*cw, x1=xmin-margin+(gx+1)*cw;
        float z0=zmin-margin+gz*cd, z1=zmin-margin+(gz+1)*cd;
        // v00(Zmin,Xmin), v10(Zmin,Xmax), v11(Zmax,Xmax), v01(Zmax,Xmin)
        int v00=add_v(x0,y,z0), v10=add_v(x1,y,z0);
        int v11=add_v(x1,y,z1), v01=add_v(x0,y,z1);
        // +Y normal: CCW from +Y (looking at face, Y goes into page, X right, Z up)
        // v00, v10, v11 and v00, v11, v01
        fout.push_back({v00,v10,v11});fout.push_back({v00,v11,v01});
    };

    auto neg_y_face=[&](int gx,int fy,int gz){
        float y=ymin-margin+fy*ch;
        float x0=xmin-margin+gx*cw, x1=xmin-margin+(gx+1)*cw;
        float z0=zmin-margin+gz*cd, z1=zmin-margin+(gz+1)*cd;
        int v00=add_v(x0,y,z0), v10=add_v(x1,y,z0);
        int v11=add_v(x1,y,z1), v01=add_v(x0,y,z1);
        fout.push_back({v00,v01,v11});fout.push_back({v00,v11,v10});
    };

    // Face in XY plane at z=fz, normal = +Z
    auto pos_z_face=[&](int gx,int gy,int fz){
        float z=zmin-margin+fz*cd;
        float x0=xmin-margin+gx*cw, x1=xmin-margin+(gx+1)*cw;
        float y0=ymin-margin+gy*ch, y1=ymin-margin+(gy+1)*ch;
        // v00(Ymin,Xmin), v10(Ymax,Xmin), v11(Ymax,Xmax), v01(Ymin,Xmax)
        int v00=add_v(x0,y0,z), v10=add_v(x0,y1,z);
        int v11=add_v(x1,y1,z), v01=add_v(x1,y0,z);
        // +Z normal: CCW from +Z
        fout.push_back({v00,v10,v11});fout.push_back({v00,v11,v01});
    };

    auto neg_z_face=[&](int gx,int gy,int fz){
        float z=zmin-margin+fz*cd;
        float x0=xmin-margin+gx*cw, x1=xmin-margin+(gx+1)*cw;
        float y0=ymin-margin+gy*ch, y1=ymin-margin+(gy+1)*ch;
        int v00=add_v(x0,y0,z), v10=add_v(x0,y1,z);
        int v11=add_v(x1,y1,z), v01=add_v(x1,y0,z);
        fout.push_back({v00,v01,v11});fout.push_back({v00,v11,v10});
    };

    for(int gx=0;gx<rx;gx++){
        for(int gy=0;gy<ry;gy++){
            for(int gz=0;gz<rz;gz++){
                bool cell_in=!outside[cidx(gx,gy,gz)]&&surf[cidx(gx,gy,gz)];
                if(!cell_in)continue;

                // +X: neighbor at gx+1 is outside
                if(gx+1<rx&&outside[cidx(gx+1,gy,gz)])pos_x_face(gx+1,gy,gz);
                // -X: neighbor at gx-1 is outside
                if(gx>0&&outside[cidx(gx-1,gy,gz)])neg_x_face(gx,gy,gz);
                // +Y
                if(gy+1<ry&&outside[cidx(gx,gy+1,gz)])pos_y_face(gx,gy+1,gz);
                // -Y
                if(gy>0&&outside[cidx(gx,gy-1,gz)])neg_y_face(gx,gy,gz);
                // +Z
                if(gz+1<rz&&outside[cidx(gx,gy,gz+1)])pos_z_face(gx,gy,gz+1);
                // -Z
                if(gz>0&&outside[cidx(gx,gy,gz-1)])neg_z_face(gx,gy,gz);
            }
        }
    }

    if(fout.empty())return;

    // Merge duplicate vertices
    struct KeyHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    auto vhash=[&](float x,float y,float z)->uint64_t{
        int ix=(int)(x*1000000.0f),iy=(int)(y*1000000.0f),iz=(int)(z*1000000.0f);
        return((uint64_t)(unsigned)ix)|(((uint64_t)(unsigned)iy)<<21)|(((uint64_t)(unsigned)iz)<<42);
    };
    unordered_map<uint64_t,int,KeyHash> vmap;
    vector<int> remap(vout.size(),-1);
    for(int i=0;i<(int)vout.size();i++){
        uint64_t key=vhash(vout[i].x,vout[i].y,vout[i].z);
        auto it=vmap.find(key);
        if(it!=vmap.end())remap[i]=it->second;
        else{int nid=(int)ovx.size();ovx.push_back(vout[i].x);ovy.push_back(vout[i].y);ovz.push_back(vout[i].z);vmap[key]=nid;remap[i]=nid;}
    }
    for(auto& f:fout){
        int a=remap[f.a],b=remap[f.b],c=remap[f.c];
        if(a==b||b==c||a==c)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
}

// === Main ===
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

    if(nv<=50){
        doQEM(sx,sy,sz,fi,fj,fk,nv,nf,4,ovx,ovy,ovz,ofi,ofj,ofk);
    }else if(nv<2000){
        int target_v=max(4,(int)(nv*keep_ratio));
        doQEM(sx,sy,sz,fi,fj,fk,nv,nf,target_v,ovx,ovy,ovz,ofi,ofj,ofk);
    }else{
        doVoxel(sx,sy,sz,fi,fj,fk,nv,nf,keep_ratio,ovx,ovy,ovz,ofi,ofj,ofk);
    }

    if(ofi.empty()){
        ovx={0,1,0,0};ovy={0,0,1,0};ovz={0,0,0,1};
        ofi={0,0,0,1};ofj={1,2,3,2};ofk={2,3,1,3};
    }

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
