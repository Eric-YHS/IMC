// Debug version of qem_solver — logs vertex reduction to stderr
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

struct Vec3 { float x,y,z; };
static inline Vec3 operator-(Vec3 a,Vec3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
static inline Vec3 operator+(Vec3 a,Vec3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
static inline Vec3 cross(Vec3 a,Vec3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static inline float dot(Vec3 a,Vec3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static inline float len2(Vec3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

struct Quadric {float a=0,b=0,c=0,d=0,e=0,f=0,g=0,h=0,i=0,j=0;};
static void qAdd(Quadric& q,const Quadric& r){
    q.a+=r.a;q.b+=r.b;q.c+=r.c;q.d+=r.d;q.e+=r.e;
    q.f+=r.f;q.g+=r.g;q.h+=r.h;q.i+=r.i;q.j+=r.j;
}
static float qEval(const Quadric& q,float x,float y,float z){
    return q.a*x*x+2*q.b*x*y+2*q.c*x*z+2*q.d*x+q.e*y*y+2*q.f*y*z+2*q.g*y+q.h*z*z+2*q.i*z+q.j;
}
static void qPlane(Quadric& q,float nx,float ny,float nz,float nd,float w){
    q.a+=w*nx*nx;q.b+=w*nx*ny;q.c+=w*nx*nz;q.d+=w*nx*nd;
    q.e+=w*ny*ny;q.f+=w*ny*nz;q.g+=w*ny*nd;
    q.h+=w*nz*nz;q.i+=w*nz*nd;q.j+=w*nd*nd;
}
struct Mesh {vector<float> vx,vy,vz;vector<int> fi,fj,fk;int nv()const{return(int)vx.size();}int nf()const{return(int)fi.size();}Vec3 vpos(int i)const{return{vx[i],vy[i],vz[i]};}};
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

static bool hasTriangleFlip(const float* vx,const float* vy,const float* vz,int v0,int v1,int a,int b){
    float ex=vx[b]-vx[a],ey=vy[b]-vy[a],ez=vz[b]-vz[a];
    float ecx=vx[v0]-vx[a],ecy=vy[v0]-vy[a],ecz=vz[v0]-vz[a];
    float nbc_x=ey*ecz-ez*ecy,nbc_y=ez*ecx-ex*ecz,nbc_z=ex*ecy-ey*ecx;
    float edx=vx[v1]-vx[a],edy=vy[v1]-vy[a],edz=vz[v1]-vz[a];
    float nbd_x=ey*edz-ez*edy,nbd_y=ez*edx-ex*edz,nbd_z=ex*edy-ey*edx;
    float ndp=nbc_x*nbd_x+nbc_y*nbd_y+nbc_z*nbd_z;
    float nbc2=nbc_x*nbc_x+nbc_y*nbc_y+nbc_z*nbc_z;
    float nbd2=nbd_x*nbd_x+nbd_y*nbd_y+nbd_z*nbd_z;
    return ndp<=0.25f*sqrtf(nbc2*nbd2);
}

struct Collapse {float error;int v0,v1;float tx,ty,tz;};
static Collapse computeCollapse(const Quadric& q0,const Quadric& q1,float x0,float y0,float z0,float x1,float y1,float z1){
    Quadric q=q0;qAdd(q,q1);
    float det=q.a*(q.e*q.h-q.f*q.f)-q.b*(q.b*q.h-q.f*q.c)+q.c*(q.b*q.f-q.e*q.c);
    Collapse c;
    if(fabsf(det)>1e-10f){
        float inv=1.0f/det;
        c.tx=((-q.d)*(q.e*q.h-q.f*q.f)-q.b*((-q.g)*q.h-q.f*(-q.i))+q.c*((-q.g)*q.f-q.e*(-q.i)))*inv;
        c.ty=(q.a*((-q.g)*q.h-q.f*(-q.i))-(-q.d)*(q.b*q.h-q.f*q.c)+q.c*(q.b*(-q.i)-(-q.g)*q.c))*inv;
        c.tz=(q.a*(q.e*(-q.i)-(-q.g)*q.f)-q.b*(q.b*(-q.i)-(-q.g)*q.c)+(-q.d)*(q.b*q.f-q.e*q.c))*inv;
    }else{c.tx=(x0+x1)*0.5f;c.ty=(y0+y1)*0.5f;c.tz=(z0+z1)*0.5f;}
    c.error=qEval(q,c.tx,c.ty,c.tz);if(c.error<0)c.error=0;
    return c;
}

static Mesh simplify(const Mesh& src,int target_v){
    int nv=src.nv(),nf=src.nf();
    fprintf(stderr,"[QEM] start: nv=%d nf=%d target=%d\n",nv,nf,target_v);
    if(nv<=target_v||nv<=4){fprintf(stderr,"[QEM] skip (nv<=target or nv<=4)\n");return src;}

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[src.fi[i]].push_back(i);vf[src.fj[i]].push_back(i);vf[src.fk[i]].push_back(i);}
    vector<unordered_set<int>> vert_adj(nv);
    for(int i=0;i<nf;i++){int a=src.fi[i],b=src.fj[i],c=src.fk[i];vert_adj[a].insert(b);vert_adj[a].insert(c);vert_adj[b].insert(a);vert_adj[b].insert(c);vert_adj[c].insert(a);vert_adj[c].insert(b);}

    vector<Quadric> quadrics(nv);
    for(int i=0;i<nf;i++){
        Vec3 p0=src.vpos(src.fi[i]),p1=src.vpos(src.fj[i]),p2=src.vpos(src.fk[i]);
        Vec3 n=cross(p1-p0,p2-p0);float area2=len2(n);
        if(area2<1e-20f)continue;
        float inv_len=1.0f/sqrtf(area2),nx=n.x*inv_len,ny=n.y*inv_len,nz=n.z*inv_len;
        float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
        qPlane(quadrics[src.fi[i]],nx,ny,nz,nd,w);qPlane(quadrics[src.fj[i]],nx,ny,nz,nd,w);qPlane(quadrics[src.fk[i]],nx,ny,nz,nd,w);
    }

    struct HeapEntry{float error;int v0,v1;};
    vector<HeapEntry> heap;heap.reserve(nf*2);
    auto heap_cmp=[](const HeapEntry& a,const HeapEntry& b){return a.error>b.error;};
    make_heap(heap.begin(),heap.end(),heap_cmp);
    vector<float> best_error(nv,1e38f);
    vector<int> alive(nv,1),rep(nv);
    for(int i=0;i<nv;i++)rep[i]=i;
    auto find_rep=[&](int x)->int{while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}return x;};

    unordered_set<uint64_t> in_heap;
    auto push_edge=[&](int a,int b){
        if(a==b)return;if(a>b)swap(a,b);
        uint64_t key=((uint64_t)a<<32)|b;
        if(in_heap.count(key))return;in_heap.insert(key);
        Collapse c=computeCollapse(quadrics[a],quadrics[b],src.vx[a],src.vy[a],src.vz[a],src.vx[b],src.vy[b],src.vz[b]);
        c.v0=a;c.v1=b;
        float&ba=best_error[a],&bb=best_error[b];
        if(c.error<ba||c.error<bb){if(c.error<ba)ba=c.error;if(c.error<bb)bb=c.error;heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),heap_cmp);}
    };

    for(int i=0;i<nf;i++){
        int v[3]={src.fi[i],src.fj[i],src.fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);uint64_t key=((uint64_t)a<<32)|b;if(in_heap.count(key))continue;in_heap.insert(key);
            Collapse c=computeCollapse(quadrics[a],quadrics[b],src.vx[a],src.vy[a],src.vz[a],src.vx[b],src.vy[b],src.vz[b]);c.v0=a;c.v1=b;
            best_error[a]=min(best_error[a],c.error);best_error[b]=min(best_error[b],c.error);heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),heap_cmp);}
    }

    vector<int> fa(nf),fb(nf),fc(nf);
    for(int i=0;i<nf;i++){fa[i]=src.fi[i];fb[i]=src.fj[i];fc[i]=src.fk[i];}
    vector<unordered_set<int>> vf_dyn(nv);
    for(int i=0;i<nf;i++){vf_dyn[src.fi[i]].insert(i);vf_dyn[src.fj[i]].insert(i);vf_dyn[src.fk[i]].insert(i);}
    vector<float> wx=src.vx,wy=src.vy,wz=src.vz;

    int cur_v=nv,iterations=0,max_iter=min(nv*2,2000000);
    int cnt_link=0,cnt_flip=0,cnt_ok=0;

    while(cur_v>target_v&&!heap.empty()&&iterations<max_iter){
        iterations++;
        pop_heap(heap.begin(),heap.end(),heap_cmp);HeapEntry top=heap.back();heap.pop_back();
        int r0=find_rep(top.v0),r1=find_rep(top.v1);
        if(r0==r1||!alive[r0]||!alive[r1])continue;
        if(top.error>best_error[r0]&&top.error>best_error[r1])continue;
        if(r0>r1)swap(r0,r1);

        const auto&f0=vf_dyn[r0];const auto&f1_set=vf_dyn[r1];
        unordered_set<int> shared_faces;
        if(f0.size()<f1_set.size()){for(int fi:f0)if(f1_set.count(fi))shared_faces.insert(fi);}
        else{for(int fi:f1_set)if(f0.count(fi))shared_faces.insert(fi);}

        unordered_set<int> shared_nbrs;
        for(int fi:shared_faces){int v[3]={fa[fi],fb[fi],fc[fi]};for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r!=r0&&r!=r1)shared_nbrs.insert(r);}}
        if((int)shared_nbrs.size()!=(int)shared_faces.size()){cnt_link++;continue;}

        bool flips=false;
        for(int fi:f0){if(shared_faces.count(fi))continue;int v[3]={fa[fi],fb[fi],fc[fi]};int o1=-1,o2=-1;for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r==r0)continue;if(o1<0)o1=r;else o2=r;}if(o1<0||o2<0)continue;if(hasTriangleFlip(wx.data(),wy.data(),wz.data(),o1,o2,r0,r1)){flips=true;break;}}
        if(!flips){for(int fi:f1_set){if(shared_faces.count(fi))continue;int v[3]={fa[fi],fb[fi],fc[fi]};int o1=-1,o2=-1;for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r==r1)continue;if(o1<0)o1=r;else o2=r;}if(o1<0||o2<0)continue;if(hasTriangleFlip(wx.data(),wy.data(),wz.data(),o1,o2,r1,r0)){flips=true;break;}}}
        if(flips){cnt_flip++;continue;}

        Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);
        wx[r0]=c.tx;wy[r0]=c.ty;wz[r0]=c.tz;
        qAdd(quadrics[r0],quadrics[r1]);alive[r1]=0;rep[r1]=r0;

        vector<int> r1_faces(vf_dyn[r1].begin(),vf_dyn[r1].end());
        for(int fi:r1_faces){if(fa[fi]==r1)fa[fi]=r0;if(fb[fi]==r1)fb[fi]=r0;if(fc[fi]==r1)fc[fi]=r0;vf_dyn[r0].insert(fi);vf_dyn[r1].erase(fi);}
        vector<int> r0_faces(vf_dyn[r0].begin(),vf_dyn[r0].end());
        for(int fi:r0_faces){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);if(ra==rb||rb==rc||ra==rc){vf_dyn[ra].erase(fi);vf_dyn[rb].erase(fi);vf_dyn[rc].erase(fi);}}
        unordered_set<int> nbrs;
        for(int fi:vf_dyn[r0]){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);if(ra!=r0)nbrs.insert(ra);if(rb!=r0)nbrs.insert(rb);if(rc!=r0)nbrs.insert(rc);}
        for(int nb:nbrs)push_edge(r0,nb);
        cur_v--;cnt_ok++;
    }

    fprintf(stderr,"[QEM] done: cur_v=%d target=%d iterations=%d ok=%d link=%d flip=%d heap=%d\n",
        cur_v,target_v,iterations,cnt_ok,cnt_link,cnt_flip,(int)heap.size());

    vector<int> new_id(nv,-1);Mesh result;
    for(int i=0;i<nv;i++){int r=find_rep(i);if(alive[r]&&new_id[r]<0){new_id[r]=result.nv();result.vx.push_back(wx[r]);result.vy.push_back(wy[r]);result.vz.push_back(wz[r]);}}
    struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_set<uint64_t,PHash> seen_f;
    for(int i=0;i<nf;i++){int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);int na=new_id[ra],nb=new_id[rb],nc=new_id[rc];if(na<0||nb<0||nc<0||na==nb||nb==nc||na==nc)continue;int mn=min({na,nb,nc}),mx=max({na,nb,nc}),md=na+nb+nc-mn-mx;uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;if(seen_f.count(key))continue;seen_f.insert(key);result.fi.push_back(na);result.fj.push_back(nb);result.fk.push_back(nc);}
    fprintf(stderr,"[QEM] output: nv=%d nf=%d\n",result.nv(),result.nf());
    return result;
}

int main(){
    Mesh src;load(src);
    int nv=src.nv();
    if(nv<=4){save(src);return 0;}
    double keep_ratio=0.02;
    int target_v=max(4,(int)(nv*keep_ratio));
    fprintf(stderr,"[MAIN] nv=%d target=%d ratio=%.4f\n",nv,target_v,keep_ratio);
    Mesh result=simplify(src,target_v);
    save(result);
    return 0;
}
