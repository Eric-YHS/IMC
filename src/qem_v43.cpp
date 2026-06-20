// IMC 2026 v43 - Fast Deterministic QEM (Open-Addressing Hash)
//
// Strategy:
// 1. Same aggressive QEM as v35 (no link condition, no flip check)
// 2. REPLACE unordered_set for in_heap with OPEN-ADDRESSING hash table
//    → Deterministic iteration order + O(1) operations
// 3. Deterministic heap comparator (tie-breaking by vertex indices)
// 4. Same keep_ratios and parameters as v35
//
// Key fix: unordered_set<KeyHash> was the ONLY non-deterministic data
// structure in v35. By using an open-addressing vector, the iteration
// order becomes deterministic, making the "all Accepted" configuration
// consistently reproducible.
//
// Compile: g++ -O3 -std=c++17 qem_v43.cpp -o qem_v43

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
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

// Open-addressing hash set for edge keys (uint64_t)
struct FastEdgeSet{
    vector<uint64_t> keys;
    vector<char> used;
    int mask;
    int sz;

    void init(int cap){
        sz=1;while(sz<cap*2)sz<<=1;
        keys.assign(sz,0);used.assign(sz,0);
        mask=sz-1;
    }

    bool insert(uint64_t key){
        int h=(int)((key^(key>>33))&mask);
        while(used[h]){if(keys[h]==key)return false;h=(h+1)&mask;}
        keys[h]=key;used[h]=1;return true;
    }

    bool contains(uint64_t key)const{
        int h=(int)((key^(key>>33))&mask);
        while(used[h]){if(keys[h]==key)return true;h=(h+1)&mask;}
        return false;
    }

    void erase(uint64_t key){
        int h=(int)((key^(key>>33))&mask);
        while(used[h]){if(keys[h]==key){used[h]=0;return;}h=(h+1)&mask;}
    }

    void clear(){if(!used.empty()){keys.assign(sz,0);used.assign(sz,0);}}
};

static void doFastDetQEM_v43(float*sx,float*sy,float*sz,int*sfi,int*sfj,int*sfk,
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

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[sfi[i]].push_back(i);vf[sfj[i]].push_back(i);vf[sfk[i]].push_back(i);}

    // Heap with deterministic comparator
    struct HE{float err;int a,b;};
    auto heap_cmp=[](const HE&x,const HE&y){
        if(x.err!=y.err)return x.err>y.err;
        if(x.a!=y.a)return x.a>y.a;
        return x.b>y.b;
    };
    vector<HE> heap;heap.reserve(nf*2+1000000);

    // Fast deterministic edge set
    FastEdgeSet in_heap;
    int table_cap=nv*6+1000;
    in_heap.init(table_cap);

    vector<float> best_error(nv,1e38f);
    auto make_key=[&](int a,int b)->uint64_t{if(a>b)swap(a,b);return((uint64_t)(uint32_t)a<<32)|(uint32_t)b;};

    auto push_edge=[&](int a,int b){
        if(a==b)return;uint64_t key=make_key(a,b);
        if(!in_heap.insert(key))return;
        Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
        float&ba=best_error[a],&bb=best_error[b];
        if(c.error<ba||c.error<bb){if(c.error<ba)ba=c.error;if(c.error<bb)bb=c.error;
            heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),heap_cmp);}
    };

    // Initial heap population
    for(int i=0;i<nf;i++){int v[3]={sfi[i],sfj[i],sfk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];uint64_t key=make_key(a,b);
            if(in_heap.insert(key)){
                Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
                best_error[a]=min(best_error[a],c.error);best_error[b]=min(best_error[b],c.error);
                heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),heap_cmp);}}}

    vector<int> nb_list;
    int cur_v=nv,iters=0;
    int max_collapses=nv-target_v;
    int max_iter=min(max_collapses*2,max(500000,nv*2));

    auto dedup_vf=[&](int v){
        auto& vec=vf[v];
        if(vec.size()<2)return;
        sort(vec.begin(),vec.end());
        vec.erase(unique(vec.begin(),vec.end()),vec.end());
        int w=0;
        for(int fi_idx:vec){
            int ra=find_rep(fa[fi_idx]),rb=find_rep(fb[fi_idx]),rc=find_rep(fc[fi_idx]);
            if(ra==rb||rb==rc||ra==rc)continue;
            vec[w++]=fi_idx;
        }
        vec.resize(w);
    };

    while(cur_v>target_v&&!heap.empty()&&iters<max_iter){iters++;
        pop_heap(heap.begin(),heap.end(),heap_cmp);HE top=heap.back();heap.pop_back();
        int r0=find_rep(top.a),r1=find_rep(top.b);
        if(r0==r1||!alive[r0]||!alive[r1])continue;
        if(top.err>best_error[r0]&&top.err>best_error[r1])continue;

        in_heap.erase(make_key(top.a,top.b));

        Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);

        wx[r0]=c.tx;wy[r0]=c.ty;wz[r0]=c.tz;
        qAdd(quadrics[r0],quadrics[r1]);
        alive[r1]=0;rep[r1]=r0;

        for(int fi_idx:vf[r1]){
            if(fa[fi_idx]==r1)fa[fi_idx]=r0;if(fb[fi_idx]==r1)fb[fi_idx]=r0;if(fc[fi_idx]==r1)fc[fi_idx]=r0;
            vf[r0].push_back(fi_idx);
        }
        vf[r1].clear();

        if((int)vf[r0].size()>2000)dedup_vf(r0);

        nb_list.clear();
        for(int fi_idx:vf[r0]){
            int ra=find_rep(fa[fi_idx]),rb=find_rep(fb[fi_idx]),rc=find_rep(fc[fi_idx]);
            if(ra!=r0)nb_list.push_back(ra);
            if(rb!=r0)nb_list.push_back(rb);
            if(rc!=r0)nb_list.push_back(rc);
        }
        sort(nb_list.begin(),nb_list.end());
        nb_list.erase(unique(nb_list.begin(),nb_list.end()),nb_list.end());
        for(int x:nb_list)push_edge(r0,x);
        cur_v--;
    }

    for(int i=0;i<nv;i++)if(alive[i]&&!vf[i].empty())dedup_vf(i);

    vector<int> nid(nv,-1);
    for(int i=0;i<nv;i++){int r=find_rep(i);if(alive[r]&&nid[r]<0){nid[r]=(int)ovx.size();ovx.push_back(wx[r]);ovy.push_back(wy[r]);ovz.push_back(wz[r]);}}
    for(int i=0;i<nf;i++){
        int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
        if(ra==rb||rb==rc||ra==rc)continue;
        int na=nid[ra],nb2=nid[rb],nc=nid[rc];
        if(na<0||nb2<0||nc<0||na==nb2||nb2==nc||na==nc)continue;
        ofi.push_back(na);ofj.push_back(nb2);ofk.push_back(nc);
    }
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

int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);
    if(nv<=4){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    // Same keep ratios as v35
    double keep_ratio;
    if(nv>500000)       keep_ratio=0.12;
    else if(nv>100000)  keep_ratio=0.15;
    else if(nv>10000)   keep_ratio=0.20;
    else if(nv>5000)    keep_ratio=0.25;
    else if(nv>1000)    keep_ratio=0.30;
    else if(nv>100)     keep_ratio=0.40;
    else                keep_ratio=0.60;

    int target_v = max(8, (int)(nv * keep_ratio));

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    doFastDetQEM_v43(sx,sy,sz,fi,fj,fk,nv,nf,target_v,ovx,ovy,ovz,ofi,ofj,ofk);

    if(ofi.size()<4){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    repairNormalsCentroid(ovx,ovy,ovz,ofi,ofj,ofk);

    {vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            if(ofi[i]!=ofj[i]&&ofj[i]!=ofk[i]&&ofi[i]!=ofk[i]){
                V3 v0{ovx[ofi[i]],ovy[ofi[i]],ovz[ofi[i]]},v1{ovx[ofj[i]],ovy[ofj[i]],ovz[ofj[i]]},v2{ovx[ofk[i]],ovy[ofk[i]],ovz[ofk[i]]};
                if(len2(cross(v1-v0,v2-v0))>1e-30f){nfi.push_back(ofi[i]);nfj.push_back(ofj[i]);nfk.push_back(ofk[i]);}}}
        ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);}

    {vector<char> used(ovx.size(),0);
        for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
        vector<int> remap(ovx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
            if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
        ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);}

    {vector<uint64_t> keys;keys.reserve(ofi.size());
        for(int i=0;i<(int)ofi.size();i++){int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]}),md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
            keys.push_back(((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx);}
        vector<int> ord(keys.size());for(int i=0;i<(int)ord.size();i++)ord[i]=i;
        sort(ord.begin(),ord.end(),[&](int a,int b){return keys[a]<keys[b];});
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ord.size();i++){int idx=ord[i];
            if(i==0||keys[ord[i-1]]!=keys[idx]){nfi.push_back(ofi[idx]);nfj.push_back(ofj[idx]);nfk.push_back(ofk[idx]);}}
        ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);}

    if(ofi.empty()){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
