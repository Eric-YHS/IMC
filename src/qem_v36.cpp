// IMC 2026 v36 - Two-Stage QEM: Safe → Aggressive
//
// Strategy:
// 1. Stage 1: Standard QEM WITH link condition, NO flip check (like v28)
//    → guaranteed valid mesh, ~12% compression, good SSIM
// 2. Extract surviving mesh from stage 1
// 3. Stage 2: Aggressive QEM WITHOUT link condition on the reduced mesh
//    → further compression on smaller dataset (bounded memory/time)
// 4. Centroid normal repair + cleanup
//
// Key insight: Stage 2 operates on a smaller mesh, so memory/time of
// aggressive QEM is proportionally reduced. Total compression = compound.
//
// Compile: g++ -O3 -std=c++17 qem_v36.cpp -o qem_v36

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

struct KeyHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};

// ====== STAGE 1: Safe QEM with link condition, no flip check ======
static void stage1SafeQEM(
    float*sx,float*sy,float*sz,int*sfi,int*sfj,int*sfk,int nv,int nf,
    vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
    vector<int>&ofi,vector<int>&ofj,vector<int>&ofk)
{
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

    struct HE{float err;int a,b;};vector<HE> heap;heap.reserve(nf*2);
    unordered_set<uint64_t,KeyHash> in_heap;vector<float> best_error(nv,1e38f);

    auto make_key=[&](int a,int b)->uint64_t{if(a>b)swap(a,b);return((uint64_t)(uint32_t)a<<32)|(uint32_t)b;};

    auto push_edge=[&](int a,int b){
        if(a==b)return;uint64_t key=make_key(a,b);
        if(in_heap.count(key))return;in_heap.insert(key);
        Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
        float&ba=best_error[a],&bb=best_error[b];
        if(c.error<ba||c.error<bb){if(c.error<ba)ba=c.error;if(c.error<bb)bb=c.error;
            heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});}
    };

    for(int i=0;i<nf;i++){int v[3]={sfi[i],sfj[i],sfk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];uint64_t key=make_key(a,b);
            if(!in_heap.count(key)){in_heap.insert(key);
                Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
                best_error[a]=min(best_error[a],c.error);best_error[b]=min(best_error[b],c.error);
                heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});}}}

    vector<char> sf_mark(nf,0);vector<int> sf_vec,sn_vec;
    int max_iter=nv>500000?min(nv*30,20000000):nv*12;

    // Collapse loop: accept all collapses with link condition
    for(int iter=0;iter<max_iter&&!heap.empty();iter++){
        pop_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});HE top=heap.back();heap.pop_back();
        int r0=find_rep(top.a),r1=find_rep(top.b);
        if(r0==r1||!alive[r0]||!alive[r1])continue;
        if(top.err>best_error[r0]&&top.err>best_error[r1])continue;
        in_heap.erase(make_key(top.a,top.b));
        if(r0>r1)swap(r0,r1);

        // Link condition check
        sf_vec.clear();
        const auto&vfs0=vf_set[r0],&vfs1=vf_set[r1];
        if(vf_vec[r0].size()<vf_vec[r1].size())
            for(int fi:vf_vec[r0])if(vfs1.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        else
            for(int fi:vf_vec[r1])if(vfs0.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        sn_vec.clear();
        for(int fi:sf_vec){int v[3]={fa[fi],fb[fi],fc[fi]};
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r!=r0&&r!=r1)sn_vec.push_back(r);}}
        sort(sn_vec.begin(),sn_vec.end());sn_vec.erase(unique(sn_vec.begin(),sn_vec.end()),sn_vec.end());
        if((int)sn_vec.size()!=(int)sf_vec.size()){for(int fi:sf_vec)sf_mark[fi]=0;continue;}

        Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);

        // Accept collapse (no flip check)
        wx[r0]=c.tx;wy[r0]=c.ty;wz[r0]=c.tz;
        qAdd(quadrics[r0],quadrics[r1]);
        alive[r1]=0;rep[r1]=r0;

        for(int fi:vf_vec[r1]){
            if(fa[fi]==r1)fa[fi]=r0;if(fb[fi]==r1)fb[fi]=r0;if(fc[fi]==r1)fc[fi]=r0;
            vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);vf_set[r1].erase(fi);
        }
        vf_vec[r1].clear();
        vector<int> r0f=vf_vec[r0];vf_vec[r0].clear();vf_set[r0].clear();
        for(int fi:r0f){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra==rb||rb==rc||ra==rc)continue;vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);}
        vector<int> nb_vec;
        for(int fi:vf_vec[r0]){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra!=r0)nb_vec.push_back(ra);if(rb!=r0)nb_vec.push_back(rb);if(rc!=r0)nb_vec.push_back(rc);}
        sort(nb_vec.begin(),nb_vec.end());nb_vec.erase(unique(nb_vec.begin(),nb_vec.end()),nb_vec.end());
        for(int x:nb_vec){uint64_t key=make_key(r0,x);in_heap.erase(key);}
        for(int x:nb_vec)push_edge(r0,x);
        for(int fi:sf_vec)sf_mark[fi]=0;
    }

    // Extract
    vector<int> nid(nv,-1);
    for(int i=0;i<nv;i++){int r=find_rep(i);if(alive[r]&&nid[r]<0){nid[r]=(int)ovx.size();ovx.push_back(wx[r]);ovy.push_back(wy[r]);ovz.push_back(wz[r]);}}
    for(int i=0;i<nf;i++){int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
        if(ra==rb||rb==rc||ra==rc)continue;
        int na=nid[ra],nb2=nid[rb],nc=nid[rc];
        if(na<0||nb2<0||nc<0||na==nb2||nb2==nc||na==nc)continue;
        ofi.push_back(na);ofj.push_back(nb2);ofk.push_back(nc);}
}

// ====== STAGE 2: Aggressive QEM without link condition ======
static void stage2AggressiveQEM(
    vector<float>&vx,vector<float>&vy,vector<float>&vz,
    vector<int>&in_fi,vector<int>&in_fj,vector<int>&in_fk,
    int target_v)
{
    int nv=(int)vx.size(),nf=(int)in_fi.size();
    if(nv<=target_v||nf<4)return;

    vector<Quadric> quadrics(nv);
    for(int i=0;i<nf;i++){
        V3 p0{vx[in_fi[i]],vy[in_fi[i]],vz[in_fi[i]]},p1{vx[in_fj[i]],vy[in_fj[i]],vz[in_fj[i]]},p2{vx[in_fk[i]],vy[in_fk[i]],vz[in_fk[i]]};
        V3 n=cross(p1-p0,p2-p0);float area2=len2(n);
        if(area2<1e-20f)continue;
        float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
        float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
        qPlane(quadrics[in_fi[i]],nx,ny,nz,nd,w);qPlane(quadrics[in_fj[i]],nx,ny,nz,nd,w);qPlane(quadrics[in_fk[i]],nx,ny,nz,nd,w);
    }

    vector<float> wx=vx,wy=vy,wz=vz;
    vector<int> fa=in_fi,fb=in_fj,fc=in_fk;
    vector<int> alive(nv,1),rep(nv);for(int i=0;i<nv;i++)rep[i]=i;
    auto find_rep=[&](int x)->int{while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}return x;};

    // Face lists: vector only (no hash set for memory efficiency)
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[in_fi[i]].push_back(i);vf[in_fj[i]].push_back(i);vf[in_fk[i]].push_back(i);}

    struct HE{float err;int a,b;};vector<HE> heap;heap.reserve(nf);
    unordered_set<uint64_t,KeyHash> in_heap;vector<float> best_error(nv,1e38f);

    auto make_key=[&](int a,int b)->uint64_t{if(a>b)swap(a,b);return((uint64_t)(uint32_t)a<<32)|(uint32_t)b;};

    auto push_edge=[&](int a,int b){
        if(a==b)return;uint64_t key=make_key(a,b);
        if(in_heap.count(key))return;in_heap.insert(key);
        Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
        float&ba=best_error[a],&bb=best_error[b];
        if(c.error<ba||c.error<bb){if(c.error<ba)ba=c.error;if(c.error<bb)bb=c.error;
            heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});}
    };

    for(int i=0;i<nf;i++){int v[3]={in_fi[i],in_fj[i],in_fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];uint64_t key=make_key(a,b);
            if(!in_heap.count(key)){in_heap.insert(key);
                Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
                best_error[a]=min(best_error[a],c.error);best_error[b]=min(best_error[b],c.error);
                heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});}}}

    vector<int> nb_list;
    int cur_v=nv;
    int max_iter=min((nv-target_v)*2,nv>50000?8000000:nv*4);

    auto dedup_vf=[&](int v){
        auto& vec=vf[v];
        if(vec.size()<2)return;
        sort(vec.begin(),vec.end());
        vec.erase(unique(vec.begin(),vec.end()),vec.end());
        int w=0;
        for(int fi:vec){
            int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra==rb||rb==rc||ra==rc)continue;
            vec[w++]=fi;
        }
        vec.resize(w);
    };

    for(int iter=0;iter<max_iter&&cur_v>target_v&&!heap.empty();iter++){
        pop_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});HE top=heap.back();heap.pop_back();
        int r0=find_rep(top.a),r1=find_rep(top.b);
        if(r0==r1||!alive[r0]||!alive[r1])continue;
        if(top.err>best_error[r0]&&top.err>best_error[r1])continue;
        in_heap.erase(make_key(top.a,top.b));

        Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);

        // ACCEPT ALL — no link condition, no flip check
        wx[r0]=c.tx;wy[r0]=c.ty;wz[r0]=c.tz;
        qAdd(quadrics[r0],quadrics[r1]);
        alive[r1]=0;rep[r1]=r0;

        for(int fi:vf[r1]){
            if(fa[fi]==r1)fa[fi]=r0;if(fb[fi]==r1)fb[fi]=r0;if(fc[fi]==r1)fc[fi]=r0;
            vf[r0].push_back(fi);
        }
        vf[r1].clear();

        if((int)vf[r0].size()>3000)dedup_vf(r0);

        nb_list.clear();
        for(int fi:vf[r0]){
            int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra!=r0)nb_list.push_back(ra);if(rb!=r0)nb_list.push_back(rb);if(rc!=r0)nb_list.push_back(rc);
        }
        sort(nb_list.begin(),nb_list.end());
        nb_list.erase(unique(nb_list.begin(),nb_list.end()),nb_list.end());
        for(int x:nb_list)push_edge(r0,x);
        cur_v--;
    }

    for(int i=0;i<nv;i++)if(alive[i]&&!vf[i].empty())dedup_vf(i);

    // Extract
    vector<float> nvx,nvy,nvz;vector<int> nid(nv,-1);
    for(int i=0;i<nv;i++){int r=find_rep(i);if(alive[r]&&nid[r]<0){nid[r]=(int)nvx.size();nvx.push_back(wx[r]);nvy.push_back(wy[r]);nvz.push_back(wz[r]);}}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<nf;i++){int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
        if(ra==rb||rb==rc||ra==rc)continue;
        int na=nid[ra],nb2=nid[rb],nc=nid[rc];
        if(na<0||nb2<0||nc<0||na==nb2||nb2==nc||na==nc)continue;
        nfi.push_back(na);nfj.push_back(nb2);nfk.push_back(nc);}
    vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);
    in_fi.swap(nfi);in_fj.swap(nfj);in_fk.swap(nfk);
}

static void repairNormalsCentroid(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                                   vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nv=(int)vx.size(),nf=(int)fi.size();
    if(nv==0||nf==0)return;
    float cx=0,cy=0,cz=0;
    for(int i=0;i<nv;i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}
    cx/=nv;cy/=nv;cz/=nv;
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i],c=fk[i];
        float fcx=(vx[a]+vx[b]+vx[c])/3.0f,fcy=(vy[a]+vy[b]+vy[c])/3.0f,fcz=(vz[a]+vz[b]+vz[c])/3.0f;
        V3 n=cross(V3{vx[b]-vx[a],vy[b]-vy[a],vz[b]-vz[a]},V3{vx[c]-vx[b],vy[c]-vy[b],vz[c]-vz[b]});
        if(dot(n,V3{fcx-cx,fcy-cy,fcz-cz})>0){swap(fj[i],fk[i]);}
    }
}

static void cleanup(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                    vector<int>&fi,vector<int>&fj,vector<int>&fk){
    // Remove degenerate
    {vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)fi.size();i++)if(fi[i]!=fj[i]&&fj[i]!=fk[i]&&fi[i]!=fk[i]){
            V3 v0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},v1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},v2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
            if(len2(cross(v1-v0,v2-v0))>1e-30f){nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}}
        fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    // Orphans
    {vector<char> used(vx.size(),0);
        for(int i=0;i<(int)fi.size();i++){used[fi[i]]=1;used[fj[i]]=1;used[fk[i]]=1;}
        vector<int> remap(vx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(vx[i]);nvy.push_back(vy[i]);nvz.push_back(vz[i]);}
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)fi.size();i++){int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
            if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
        vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    // Dedup
    {vector<uint64_t> keys;keys.reserve(fi.size());
        for(int i=0;i<(int)fi.size();i++){int mn=min({fi[i],fj[i],fk[i]}),mx=max({fi[i],fj[i],fk[i]}),md=fi[i]+fj[i]+fk[i]-mn-mx;
            keys.push_back(((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx);}
        vector<int> ord(keys.size());for(int i=0;i<(int)ord.size();i++)ord[i]=i;
        sort(ord.begin(),ord.end(),[&](int a,int b){return keys[a]<keys[b];});
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ord.size();i++){int idx=ord[i];
            if(i==0||keys[ord[i-1]]!=keys[idx]){nfi.push_back(fi[idx]);nfj.push_back(fj[idx]);nfk.push_back(fk[idx]);}}
        fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    // Remove zeros
    {vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)fi.size();i++){
            V3 v0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},v1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},v2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
            if(len2(cross(v1-v0,v2-v0))>1e-30f){nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}}
        fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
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

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;

    // Stage 1: Safe QEM
    stage1SafeQEM(sx,sy,sz,fi,fj,fk,nv,nf,ovx,ovy,ovz,ofi,ofj,ofk);

    if(ofi.size()<4){
        for(int i=0;i<nv;i++){ovx.push_back(sx[i]);ovy.push_back(sy[i]);ovz.push_back(sz[i]);}
        for(int i=0;i<nf;i++){ofi.push_back(fi[i]);ofj.push_back(fj[i]);ofk.push_back(fk[i]);}
    }

    // Cleanup after stage 1
    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    // Stage 2: Aggressive QEM on reduced mesh — target 30-50% of stage 1 output
    int sv=(int)ovx.size();
    double stage2_keep;
    if(sv>500000)       stage2_keep=0.30;
    else if(sv>100000)  stage2_keep=0.35;
    else if(sv>10000)   stage2_keep=0.40;
    else if(sv>1000)    stage2_keep=0.50;
    else                stage2_keep=0.70;

    int target_v = max(8, (int)(sv * stage2_keep));
    stage2AggressiveQEM(ovx,ovy,ovz,ofi,ofj,ofk,target_v);

    // Normal repair + final cleanup
    repairNormalsCentroid(ovx,ovy,ovz,ofi,ofj,ofk);
    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    if(ofi.empty()){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){
        nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){
        nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
