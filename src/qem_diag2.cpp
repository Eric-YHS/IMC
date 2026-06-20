// Minimal diagnostic: copy qem_v2 replace with stderr at key points
// Build: g++ -O3 -std=c++17 qem_diag2.cpp -o qem_diag2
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

struct Vec3{float x,y,z;};
static inline Vec3 operator-(Vec3 a,Vec3 b){return{a.x-b.x,a.y-b.y,a.z-b.z};}
static inline Vec3 cross(Vec3 a,Vec3 b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static inline float dot(Vec3 a,Vec3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static inline float len2(Vec3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

struct Quadric{float a=0,b=0,c=0,d=0,e=0,f=0,g=0,h=0,i=0,j=0;};
static void qAdd(Quadric& q,const Quadric& r){q.a+=r.a;q.b+=r.b;q.c+=r.c;q.d+=r.d;q.e+=r.e;q.f+=r.f;q.g+=r.g;q.h+=r.h;q.i+=r.i;q.j+=r.j;}
static float qEval(const Quadric& q,float x,float y,float z){return q.a*x*x+2*q.b*x*y+2*q.c*x*z+2*q.d*x+q.e*y*y+2*q.f*y*z+2*q.g*y+q.h*z*z+2*q.i*z+q.j;}
static void qPlane(Quadric& q,float nx,float ny,float nz,float nd,float w){q.a+=w*nx*nx;q.b+=w*nx*ny;q.c+=w*nx*nz;q.d+=w*nx*nd;q.e+=w*ny*ny;q.f+=w*ny*nz;q.g+=w*ny*nd;q.h+=w*nz*nz;q.i+=w*nz*nd;q.j+=w*nd*nd;}

struct Mesh{vector<float> vx,vy,vz;vector<int> fi,fj,fk;int nv()const{return(int)vx.size();}int nf()const{return(int)fi.size();}};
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
static inline bool hasTriangleFlip(const float* vx0,const float* vy0,const float* vz0,int v0,int v1,int a,int b){
    float ex=vx0[b]-vx0[a],ey=vy0[b]-vy0[a],ez=vz0[b]-vz0[a];
    float ecx=vx0[v0]-vx0[a],ecy=vy0[v0]-vy0[a],ecz=vz0[v0]-vz0[a];
    float edx=vx0[v1]-vx0[a],edy=vy0[v1]-vy0[a],edz=vz0[v1]-vz0[a];
    float nbc_x=ey*ecz-ez*ecy,nbc_y=ez*ecx-ex*ecz,nbc_z=ex*ecy-ey*ecx;
    float nbd_x=ey*edz-ez*edy,nbd_y=ez*edx-ex*edz,nbd_z=ex*edy-ey*edx;
    float ndp=nbc_x*nbd_x+nbc_y*nbd_y+nbc_z*nbd_z;
    float nbc2=nbc_x*nbc_x+nbc_y*nbc_y+nbc_z*nbc_z;
    float nbd2=nbd_x*nbd_x+nbd_y*nbd_y+nbd_z*nbd_z;
    return ndp<=0.0f*sqrtf(nbc2*nbd2);
}

static Collapse computeCollapse2(const Quadric& q0,const Quadric& q1,float x0,float y0,float z0,float x1,float y1,float z1){
    Quadric q=q0;qAdd(q,q1);Collapse c;
    float det=q.a*(q.e*q.h-q.f*q.f)-q.b*(q.b*q.h-q.f*q.c)+q.c*(q.b*q.f-q.e*q.c);
    if(fabsf(det)>1e-10f){float inv=1.0f/det;
        c.tx=((-q.d)*(q.e*q.h-q.f*q.f)-q.b*((-q.g)*q.h-q.f*(-q.i))+q.c*((-q.g)*q.f-q.e*(-q.i)))*inv;
        c.ty=(q.a*((-q.g)*q.h-q.f*(-q.i))-(-q.d)*(q.b*q.h-q.f*q.c)+q.c*(q.b*(-q.i)-(-q.g)*q.c))*inv;
        c.tz=(q.a*(q.e*(-q.i)-(-q.g)*q.f)-q.b*(q.b*(-q.i)-(-q.g)*q.c)+(-q.d)*(q.b*q.f-q.e*q.c))*inv;
    }else{c.tx=(x0+x1)*0.5f;c.ty=(y0+y1)*0.5f;c.tz=(z0+z1)*0.5f;}
    c.error=qEval(q,c.tx,c.ty,c.tz);if(c.error<0)c.error=0;
    return c;
}

int main(){
    Mesh src;load(src);int nv=src.nv(),nf=src.nf();
    if(nv<=4){save(src);return 0;}

    double kr=nv>500000?0.005:nv>100000?0.01:nv>10000?0.02:nv>1000?0.05:nv>100?0.15:nv>20?0.30:0.50;
    int target_v=max(4,(int)(nv*kr));
    fprintf(stderr,"[DIAG] nv=%d nf=%d target=%d ratio=%.4f\n",nv,nf,target_v,kr);

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[src.fi[i]].push_back(i);vf[src.fj[i]].push_back(i);vf[src.fk[i]].push_back(i);}

    vector<Quadric> quadrics(nv);
    for(int i=0;i<nf;i++){
        Vec3 p0={src.vx[src.fi[i]],src.vy[src.fi[i]],src.vz[src.fi[i]]};
        Vec3 p1={src.vx[src.fj[i]],src.vy[src.fj[i]],src.vz[src.fj[i]]};
        Vec3 p2={src.vx[src.fk[i]],src.vy[src.fk[i]],src.vz[src.fk[i]]};
        Vec3 n=cross(p1-p0,p2-p0);float area2=len2(n);
        if(area2<1e-20f)continue;float il=1.0f/sqrtf(area2);
        float w=sqrtf(area2)*0.5f,nx=n.x*il,ny=n.y*il,nz=n.z*il,nd=-(nx*p0.x+ny*p0.y+nz*p0.z);
        qPlane(quadrics[src.fi[i]],nx,ny,nz,nd,w);qPlane(quadrics[src.fj[i]],nx,ny,nz,nd,w);qPlane(quadrics[src.fk[i]],nx,ny,nz,nd,w);
    }

    vector<float> wx=src.vx,wy=src.vy,wz=src.vz;
    vector<int> fa(nf),fb(nf),fc(nf);
    for(int i=0;i<nf;i++){fa[i]=src.fi[i];fb[i]=src.fj[i];fc[i]=src.fk[i];}
    vector<unordered_set<int>> vf_dyn(nv);
    for(int i=0;i<nf;i++){vf_dyn[src.fi[i]].insert(i);vf_dyn[src.fj[i]].insert(i);vf_dyn[src.fk[i]].insert(i);}

    vector<float> best_error(nv,1e38f);
    vector<int> alive(nv,1),rep(nv);
    for(int i=0;i<nv;i++)rep[i]=i;
    auto find_rep=[&](int x)->int{while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}return x;};

    struct HE{float err;int a,b;};
    vector<HE> heap;heap.reserve(nf*2);
    auto hcmp=[](const HE& x,const HE& y){return x.err>y.err;};
    make_heap(heap.begin(),heap.end(),hcmp);
    unordered_set<uint64_t> in_heap;

    auto push_edge=[&](int a,int b){
        if(a==b)return;if(a>b)swap(a,b);
        uint64_t key=((uint64_t)a<<32)|b;
        if(in_heap.count(key))return;in_heap.insert(key);
        Collapse c=computeCollapse2(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
        float&ba=best_error[a],&bb=best_error[b];
        if(c.error<ba||c.error<bb){if(c.error<ba)ba=c.error;if(c.error<bb)bb=c.error;heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),hcmp);}
    };

    for(int i=0;i<nf;i++){
        int v[3]={src.fi[i],src.fj[i],src.fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);uint64_t k2=((uint64_t)a<<32)|b;if(in_heap.count(k2))continue;in_heap.insert(k2);
            Collapse c=computeCollapse2(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
            best_error[a]=min(best_error[a],c.error);best_error[b]=min(best_error[b],c.error);heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),hcmp);}
    }
    fprintf(stderr,"[DIAG] init heap: %d edges\n",(int)heap.size());

    unordered_set<int> sf,sn,nb;
    int cur=nv,iters=0,max_iter=nv>500000?min(nv*3,4000000):min(nv*4,2000000);
    int stat_stale=0,stat_link=0,stat_flip=0,stat_ok=0;

    while(cur>target_v&&!heap.empty()&&iters<max_iter){
        iters++;
        pop_heap(heap.begin(),heap.end(),hcmp);HE top=heap.back();heap.pop_back();
        int r0=find_rep(top.a),r1=find_rep(top.b);
        if(r0==r1||!alive[r0]||!alive[r1]){stat_stale++;continue;}
        if(top.err>best_error[r0]&&top.err>best_error[r1]){stat_stale++;continue;}
        if(r0>r1)swap(r0,r1);

        sf.clear();if(vf_dyn[r0].size()<vf_dyn[r1].size()){for(int fi:vf_dyn[r0])if(vf_dyn[r1].count(fi))sf.insert(fi);}else{for(int fi:vf_dyn[r1])if(vf_dyn[r0].count(fi))sf.insert(fi);}
        sn.clear();for(int fi:sf){int v[3]={fa[fi],fb[fi],fc[fi]};for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r!=r0&&r!=r1)sn.insert(r);}}
        if((int)sn.size()!=(int)sf.size()){stat_link++;continue;}

        bool fl=false;
        for(int fi:vf_dyn[r0]){if(sf.count(fi))continue;int v[3]={fa[fi],fb[fi],fc[fi]};int o1=-1,o2=-1;
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r==r0)continue;if(o1<0)o1=r;else o2=r;}
            if(o1<0||o2<0)continue;if(hasTriangleFlip(wx.data(),wy.data(),wz.data(),o1,o2,r0,r1)){fl=true;break;}}
        if(!fl){for(int fi:vf_dyn[r1]){if(sf.count(fi))continue;int v[3]={fa[fi],fb[fi],fc[fi]};int o1=-1,o2=-1;
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r==r1)continue;if(o1<0)o1=r;else o2=r;}
            if(o1<0||o2<0)continue;if(hasTriangleFlip(wx.data(),wy.data(),wz.data(),o1,o2,r1,r0)){fl=true;break;}}}
        if(fl){stat_flip++;continue;}

        Collapse c=computeCollapse2(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);
        wx[r0]=c.tx;wy[r0]=c.ty;wz[r0]=c.tz;
        qAdd(quadrics[r0],quadrics[r1]);alive[r1]=0;rep[r1]=r0;

        vector<int> r1f(vf_dyn[r1].begin(),vf_dyn[r1].end());
        for(int fi:r1f){if(fa[fi]==r1)fa[fi]=r0;if(fb[fi]==r1)fb[fi]=r0;if(fc[fi]==r1)fc[fi]=r0;vf_dyn[r0].insert(fi);vf_dyn[r1].erase(fi);}
        vector<int> r0f(vf_dyn[r0].begin(),vf_dyn[r0].end());
        for(int fi:r0f){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);if(ra==rb||rb==rc||ra==rc){vf_dyn[ra].erase(fi);vf_dyn[rb].erase(fi);vf_dyn[rc].erase(fi);}}

        nb.clear();for(int fi:vf_dyn[r0]){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);if(ra!=r0)nb.insert(ra);if(rb!=r0)nb.insert(rb);if(rc!=r0)nb.insert(rc);}
        for(int x:nb){int a=r0,b=x;if(a>b)swap(a,b);in_heap.erase(((uint64_t)a<<32)|b);}
        for(int x:nb)push_edge(r0,x);
        cur--;stat_ok++;
    }

    fprintf(stderr,"[DIAG] cur=%d target=%d iters=%d ok=%d stale=%d link=%d flip=%d heap=%d\n",
        cur,target_v,iters,stat_ok,stat_stale,stat_link,stat_flip,(int)heap.size());

    // Pack
    vector<int> nid(nv,-1);Mesh result;
    for(int i=0;i<nv;i++){int r=find_rep(i);if(alive[r]&&nid[r]<0){nid[r]=result.nv();result.vx.push_back(wx[r]);result.vy.push_back(wy[r]);result.vz.push_back(wz[r]);}}
    unordered_set<uint64_t> seen_f2;
    for(int i=0;i<nf;i++){int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);int na=nid[ra],nb2=nid[rb],nc=nid[rc];
        if(na<0||nb2<0||nc<0||na==nb2||nb2==nc||na==nc)continue;
        int mn=min({na,nb2,nc}),mx=max({na,nb2,nc}),md=na+nb2+nc-mn-mx;uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(seen_f2.count(key))continue;seen_f2.insert(key);result.fi.push_back(na);result.fj.push_back(nb2);result.fk.push_back(nc);}
    fprintf(stderr,"[DIAG] output: nv=%d nf=%d\n",result.nv(),result.nf());
    save(result);
    return 0;
}
