// IMC 2026 v59 - QEM with sf-prioritized edge ordering
//
// Key insight: LC condition |sn|==|sf| is harder to satisfy when |sf| is large.
// Prioritize collapsing edges with FEWER shared faces first (small |sf|).
// This keeps the neighborhood structure simpler longer, allowing more collapses.
//
// Strategy: edge priority = QEM error / |sf| → lower error & simpler topology first
//
// Compile: g++ -O3 -std=c++17 qem_v59.cpp -o qem_v59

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
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,b.y-b.y,a.z-b.z};}
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

// ============ INPUT ============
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

// ============ QEM (sf-prioritized edge ordering) ============
struct Quadric{float a=0,b=0,c=0,d=0,e=0,f=0,g=0,h=0,i=0,j=0;};
inline void qClear(Quadric& q){q.a=q.b=q.c=q.d=q.e=q.f=q.g=q.h=q.i=q.j=0;}
inline void qPlane(Quadric& q,float x,float y,float z,float d,float w){
    float wx=w*x,wy=w*y,wz=w*z,wd=w*d;
    q.a+=wx*wx;q.b+=wx*wy;q.c+=wx*wz;q.d+=wx*wd;q.e+=wy*wy;q.f+=wy*wz;q.g+=wy*wd;
    q.h+=wz*wz;q.i+=wz*wd;q.j+=wd*wd;
}
inline void qAdd(Quadric& a,const Quadric& b){a.a+=b.a;a.b+=b.b;a.c+=b.c;a.d+=b.d;a.e+=b.e;a.f+=b.f;a.g+=b.g;a.h+=b.h;a.i+=b.i;a.j+=b.j;}
inline float qEval(const Quadric& q,float x,float y,float z){return q.a*x*x+2*q.b*x*y+2*q.c*x*z+2*q.d*x+q.e*y*y+2*q.f*y*z+2*q.g*y+q.h*z*z+2*q.i*z+q.j;}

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

static void doQEM_sf(float*sx,float*sy,float*sz,int*sfi,int*sfj,int*sfk,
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

    // Priority = error / |sf| (favor edges with fewer shared faces)
    struct HE{float priority;int a,b;};
    vector<HE> heap;heap.reserve(nf*2);unordered_set<uint64_t> in_heap;vector<float> best_error(nv,1e38f);
    auto push_edge=[&](int a,int b){
        if(a==b)return;if(a>b)swap(a,b);
        uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
        if(in_heap.count(key))return;in_heap.insert(key);
        // Count shared faces for priority
        int sf_count=0;const auto&vfs0=vf_set[a],&vfs1=vf_set[b];
        if(vf_vec[a].size()<vf_vec[b].size())
            for(int fi:vf_vec[a])if(vfs1.count(fi))sf_count++;
        else
            for(int fi:vf_vec[b])if(vfs0.count(fi))sf_count++;
        if(sf_count==0)return; // no shared faces = not an edge
        Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
        float priority=c.error/(float)sf_count; // lower error + fewer shared faces = higher priority
        float&ba=best_error[a],&bb=best_error[b];
        if(c.error<ba||c.error<bb){if(c.error<ba)ba=c.error;if(c.error<bb)bb=c.error;
            heap.push_back({priority,a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.priority>y.priority;});}
    };

    for(int i=0;i<nf;i++){int v[3]={sfi[i],sfj[i],sfk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
            if(!in_heap.count(key)){in_heap.insert(key);
                int sf_count=0;const auto&vfs0=vf_set[a],&vfs1=vf_set[b];
                if(vf_vec[a].size()<vf_vec[b].size())
                    for(int fi:vf_vec[a])if(vfs1.count(fi))sf_count++;
                else
                    for(int fi:vf_vec[b])if(vfs0.count(fi))sf_count++;
                if(sf_count==0)continue;
                Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
                float priority=c.error/(float)sf_count;
                best_error[a]=min(best_error[a],c.error);best_error[b]=min(best_error[b],c.error);
                heap.push_back({priority,a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.priority>y.priority;});}}
    }

    vector<char> sf_mark(nf,0);vector<int> sf_vec,sn_vec,nb_vec;
    int cur_v=nv,iters=0;
    int max_iter=nv>500000?min(nv*80,50000000):min(nv*30,15000000);
    int rebuild_cnt=0,rebuild_every=max(1500,nv/6),total_rebuilds=0,max_rebuilds=80;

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

    while(cur_v>target_v&&!heap.empty()&&iters<max_iter){iters++;
        pop_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.priority>y.priority;});HE top=heap.back();heap.pop_back();
        int r0=find_rep(top.a),r1=find_rep(top.b);
        if(r0==r1||!alive[r0]||!alive[r1])continue;
        if(r0>r1)swap(r0,r1);
        sf_vec.clear();const auto&vfs0=vf_set[r0],&vfs1=vf_set[r1];
        if(vf_vec[r0].size()<vf_vec[r1].size())
            for(int fi:vf_vec[r0])if(vfs1.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        else
            for(int fi:vf_vec[r1])if(vfs0.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        if(sf_vec.empty()){continue;}
        sn_vec.clear();
        for(int fi:sf_vec){int v[3]={fa[fi],fb[fi],fc[fi]};
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r!=r0&&r!=r1)sn_vec.push_back(r);}}
        sort(sn_vec.begin(),sn_vec.end());sn_vec.erase(unique(sn_vec.begin(),sn_vec.end()),sn_vec.end());
        // Link Condition: |sn| == |sf|
        if((int)sn_vec.size()!=(int)sf_vec.size()){for(int fi:sf_vec)sf_mark[fi]=0;continue;}
        Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);
        float tx=c.tx,ty=c.ty,tz=c.tz;
        wx[r0]=tx;wy[r0]=ty;wz[r0]=tz;
        qAdd(quadrics[r0],quadrics[r1]);
        alive[r1]=0;rep[r1]=r0;
        vector<int> r1f=vf_vec[r1];
        for(int fi:r1f){
            if(fa[fi]==r1)fa[fi]=r0;if(fb[fi]==r1)fb[fi]=r0;if(fc[fi]==r1)fc[fi]=r0;
            vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);vf_set[r1].erase(fi);
        }
        vf_vec[r1].clear();
        vector<int> r0f=vf_vec[r0];vf_vec[r0].clear();vf_set[r0].clear();
        for(int fi:r0f){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra==rb||rb==rc||ra==rc)continue;vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);}
        nb_vec.clear();for(int fi:vf_vec[r0]){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra!=r0)nb_vec.push_back(ra);if(rb!=r0)nb_vec.push_back(rb);if(rc!=r0)nb_vec.push_back(rc);}
        sort(nb_vec.begin(),nb_vec.end());nb_vec.erase(unique(nb_vec.begin(),nb_vec.end()),nb_vec.end());
        for(int x:nb_vec){int a=r0,b=x;if(a>b)swap(a,b);in_heap.erase(((uint64_t)(uint32_t)a<<32)|(uint32_t)b);}
        for(int x:nb_vec)push_edge(r0,x);
        for(int fi:sf_vec)sf_mark[fi]=0;
        cur_v--;
        if(++rebuild_cnt>=rebuild_every&&cur_v>target_v&&total_rebuilds<max_rebuilds){rebuild_cnt=0;total_rebuilds++;rebuild_all();}
    }
    vector<int> nid(nv,-1);
    for(int i=0;i<nv;i++){int r=find_rep(i);if(alive[r]&&nid[r]<0){nid[r]=(int)ovx.size();ovx.push_back(wx[r]);ovy.push_back(wy[r]);ovz.push_back(wz[r]);}}
    for(int i=0;i<nf;i++){int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
        if(ra==rb||rb==rc||ra==rc)continue;
        int na=nid[ra],nb2=nid[rb],nc=nid[rc];
        if(na<0||nb2<0||nc<0||na==nb2||nb2==nc||na==nc)continue;
        ofi.push_back(na);ofj.push_back(nb2);ofk.push_back(nc);}
}

// ============ POST-PROCESS ============
static void repairNormalsCentroid(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                                   vector<int>&fa,vector<int>&fb,vector<int>&fc){
    int nv=(int)vx.size(),nf=(int)fa.size();
    if(nv==0||nf==0)return;
    float cx=0,cy=0,cz=0;
    for(int i=0;i<nv;i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}
    cx/=nv;cy/=nv;cz/=nv;
    for(int i=0;i<nf;i++){
        int a=fa[i],b=fb[i],c=fc[i];
        V3 v0{vx[a],vy[a],vz[a]},v1{vx[b],vy[b],vz[b]},v2{vx[c],vy[c],vz[c]};
        float fcx=(vx[a]+vx[b]+vx[c])/3.0f,fcy=(vy[a]+vy[b]+vy[c])/3.0f,fcz=(vz[a]+vz[b]+vz[c])/3.0f;
        V3 n=cross(v1-v0,v2-v0);
        if(dot(n,V3{fcx-cx,fcy-cy,fcz-cz})>0){int tmp=fb[i];fb[i]=fc[i];fc[i]=tmp;}
    }
}

static void cleanupMesh(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                        vector<int>&fa,vector<int>&fb,vector<int>&fc){
    {vector<int> nfa,nfb,nfc;
        for(int i=0;i<(int)fa.size();i++){int a=fa[i],b=fb[i],c=fc[i];
            if(a==b||b==c||a==c)continue;
            V3 v0{vx[a],vy[a],vz[a]},v1{vx[b],vy[b],vz[b]},v2{vx[c],vy[c],vz[c]};
            if(len2(cross(v1-v0,v2-v0))<1e-30f)continue;nfa.push_back(a);nfb.push_back(b);nfc.push_back(c);}
        fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);}
    {struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
        unordered_set<uint64_t,PHash> seen;vector<int> nfa,nfb,nfc;
        for(int i=0;i<(int)fa.size();i++){int mn=min({fa[i],fb[i],fc[i]}),mx=max({fa[i],fb[i],fc[i]}),md=fa[i]+fb[i]+fc[i]-mn-mx;
            uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
            if(!seen.count(key)){seen.insert(key);nfa.push_back(fa[i]);nfb.push_back(fb[i]);nfc.push_back(fc[i]);}}
        fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);}
    {vector<char> used(vx.size(),0);for(int i=0;i<(int)fa.size();i++){used[fa[i]]=1;used[fb[i]]=1;used[fc[i]]=1;}
        vector<int> remap(vx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(vx[i]);nvy.push_back(vy[i]);nvz.push_back(vz[i]);}
        vector<int> nfa,nfb,nfc;
        for(int i=0;i<(int)fa.size();i++){int a=remap[fa[i]],b=remap[fb[i]],c=remap[fc[i]];
            if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfa.push_back(a);nfb.push_back(b);nfc.push_back(c);}
        vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);}
}

// ============ MAIN ============
int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    // Aggressive compression target
    double keep_ratio;
    if(nv>500000)       keep_ratio=0.003;
    else if(nv>100000)  keep_ratio=0.005;
    else if(nv>50000)   keep_ratio=0.008;
    else if(nv>10000)   keep_ratio=0.015;
    else if(nv>5000)    keep_ratio=0.030;
    else if(nv>1000)    keep_ratio=0.050;
    else if(nv>100)     keep_ratio=0.12;
    else                keep_ratio=0.50;
    int qem_target=max(8,(int)(nv*keep_ratio));

    vector<float> qvx,qvy,qvz;vector<int> qfa,qfb,qfc;
    doQEM_sf(sx,sy,sz,fi,fj,fk,nv,nf,qem_target,qvx,qvy,qvz,qfa,qfb,qfc);

    delete[] sx;delete[] sy;delete[] sz;
    delete[] fi;delete[] fj;delete[] fk;

    cleanupMesh(qvx,qvy,qvz,qfa,qfb,qfc);
    repairNormalsCentroid(qvx,qvy,qvz,qfa,qfb,qfc);
    cleanupMesh(qvx,qvy,qvz,qfa,qfb,qfc);

    if(qfa.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;
    }

    string out;out.reserve(qvx.size()*40+qfa.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)qvx.size(),(int)qfa.size());out.append(l,nn);
    for(int i=0;i<(int)qvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",qvx[i],qvy[i],qvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)qfa.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",qfa[i]+1,qfb[i]+1,qfc[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
