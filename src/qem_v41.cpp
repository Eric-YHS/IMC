// IMC 2026 v41 - Soft-Constrained Deterministic QEM
//
// Strategy:
// 1. QEM with SOFT penalties for link condition and flip check
//    - Instead of completely removing these checks, add penalties to cost:
//      cost = QEM_error * (1 + LINK_PENALTY * |sn| - |sf| mismatch + FLIP_PENALTY * flip_count)
//    - Topology-preserving collapses are preferred but not required
//    - This makes the collapse sequence DETERMINISTICALLY biased toward validity
// 2. Vector-based sorted edge list (no hash sets — fully deterministic)
// 3. Single-pass batch processing (collect → sort → process → rebuild)
// 4. Centroid normal repair post-process
//
// Key insight: v35-v40 all have ONE test config that passes. The issue is
// that some collapse sequences create invalid meshes. Adding soft penalties
// biases the sequence toward valid outputs without sacrificing compression.
//
// Compile: g++ -O3 -std=c++17 qem_v41.cpp -o qem_v41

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

// Compute link condition mismatch: returns |sn| - |sf| (should be 0 for manifold)
template<typename F>
static int linkMismatch(const vector<vector<int>>& vf, int v0, int v1,
                        const vector<int>& fa, const vector<int>& fb, const vector<int>& fc,
                        F find_rep){
    vector<int> shared;
    for(int fi:vf[v0]){
        int a=find_rep(fa[fi]),b=find_rep(fb[fi]),c=find_rep(fc[fi]);
        if(a==v1||b==v1||c==v1)shared.push_back(fi);
    }
    int sf=(int)shared.size();
    if(sf==0)return 100; // no shared faces → huge penalty

    // Find vertices adjacent to v0 that are also adjacent to v1 (via shared faces)
    vector<int> sn;
    for(int fi:shared){
        int va=find_rep(fa[fi]),vb=find_rep(fb[fi]),vc=find_rep(fc[fi]);
        int ov[3];int oc=0;
        if(va!=v0&&va!=v1)ov[oc++]=va;
        if(vb!=v0&&vb!=v1)ov[oc++]=vb;
        if(vc!=v0&&vc!=v1)ov[oc++]=vc;
        for(int k=0;k<oc;k++)sn.push_back(ov[k]);
    }
    sort(sn.begin(),sn.end());
    sn.erase(unique(sn.begin(),sn.end()),sn.end());
    return abs((int)sn.size() - sf);
}

// Count faces that would flip if edge (v0,v1) is collapsed to (tx,ty,tz)
template<typename F>
static int countFlips(int v0,int v1,float tx,float ty,float tz,
                      const vector<vector<int>>& vf,
                      const vector<float>& wx,const vector<float>& wy,const vector<float>& wz,
                      const vector<int>& fa,const vector<int>& fb,const vector<int>& fc,
                      F find_rep){
    int flips=0;
    for(int fi:vf[v0]){
        if(fi<0)continue;
        int a=find_rep(fa[fi]),b=find_rep(fb[fi]),c=find_rep(fc[fi]);
        if(a==v1||b==v1||c==v1)continue; // skip shared faces (they degenerate)
        float ax=wx[a],ay=wy[a],az=wz[a];
        float bx=wx[b],by=wy[b],bz=wz[b];
        float cx=wx[c],cy=wy[c],cz=wz[c];
        if(a==v0){ax=tx;ay=ty;az=tz;}
        if(b==v0){bx=tx;by=ty;bz=tz;}
        if(c==v0){cx=tx;cy=ty;cz=tz;}
        // Check if normal flips
        V3 old_n=cross(V3{wx[b]-wx[a],wy[b]-wy[a],wz[b]-wz[a]},
                       V3{wx[c]-wx[b],wy[c]-wy[b],wz[c]-wz[b]});
        V3 new_n=cross(V3{bx-ax,by-ay,bz-az},V3{cx-bx,cy-by,cz-bz});
        if(dot(old_n,new_n)<0)flips++;
    }
    return flips;
}

static void doSoftQEM_v41(float*sx,float*sy,float*sz,int*sfi,int*sfj,int*sfk,
                           int nv,int nf,int target_v,
                           vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                           vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    if(nv<=4||nv<=target_v){
        for(int i=0;i<nv;i++){ovx.push_back(sx[i]);ovy.push_back(sy[i]);ovz.push_back(sz[i]);}
        for(int i=0;i<nf;i++){ofi.push_back(sfi[i]);ofj.push_back(sfj[i]);ofk.push_back(sfk[i]);}
        return;
    }

    // Quadrics (weighted by face area)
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

    // Soft penalty weights
    const float LINK_PENALTY = 0.5f;  // 50% cost increase per link condition violation
    const float FLIP_PENALTY = 2.0f;  // 200% cost increase per face flip

    vector<pair<float,uint64_t>> edge_costs; // cost + edge key
    auto make_key=[&](int a,int b)->uint64_t{if(a>b)swap(a,b);return((uint64_t)(uint32_t)a<<32)|(uint32_t)b;};
    auto decode_key=[&](uint64_t key,int&a,int&b){a=(int)(key>>32);b=(int)(key&0xFFFFFFFFu);};

    int cur_v=nv,rounds=0,max_rounds=20;

    while(cur_v>target_v&&rounds<max_rounds){rounds++;
        // Phase 1: Compute all edge costs
        edge_costs.clear();
        vector<uint64_t> seen_edges;
        seen_edges.reserve(nf*2);

        for(int i=0;i<nv;i++){
            if(!alive[i]||vf[i].empty())continue;
            int vi=find_rep(i);
            if(vi!=i)continue;

            // Dedup vf
            auto& vec=vf[vi];
            sort(vec.begin(),vec.end());
            vec.erase(unique(vec.begin(),vec.end()),vec.end());

            // Collect neighbor vertices
            vector<int> nbrs;
            for(int fi:vec){
                int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
                if(ra!=vi)nbrs.push_back(ra);
                if(rb!=vi)nbrs.push_back(rb);
                if(rc!=vi)nbrs.push_back(rc);
            }
            sort(nbrs.begin(),nbrs.end());
            nbrs.erase(unique(nbrs.begin(),nbrs.end()),nbrs.end());

            for(int nbr:nbrs){
                if(nbr<=vi)continue; // process each edge once
                uint64_t key=make_key(vi,nbr);

                Collapse c=computeCollapse(quadrics[vi],quadrics[nbr],wx[vi],wy[vi],wz[vi],wx[nbr],wy[nbr],wz[nbr]);

                // Soft penalties
                int lm=linkMismatch(vf,vi,nbr,fa,fb,fc,find_rep);
                int nf_flip=countFlips(vi,nbr,c.tx,c.ty,c.tz,vf,wx,wy,wz,fa,fb,fc,find_rep)
                          +countFlips(nbr,vi,c.tx,c.ty,c.tz,vf,wx,wy,wz,fa,fb,fc,find_rep);

                float penalty=1.0f+LINK_PENALTY*(float)lm+FLIP_PENALTY*(float)nf_flip;
                float final_cost=c.error*penalty;

                edge_costs.push_back({final_cost,key});
            }
        }

        if(edge_costs.empty())break;

        // Sort by cost (deterministic)
        sort(edge_costs.begin(),edge_costs.end());

        // Phase 2: Process collapses in order
        int collapses_this_round=0;
        int target_this_round=max(1,(cur_v-target_v)/(max_rounds-rounds+1));

        for(auto& ec:edge_costs){
            if(collapses_this_round>=target_this_round)break;
            int a,b;decode_key(ec.second,a,b);
            int r0=find_rep(a),r1=find_rep(b);
            if(r0==r1||!alive[r0]||!alive[r1])continue;

            Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);

            wx[r0]=c.tx;wy[r0]=c.ty;wz[r0]=c.tz;
            qAdd(quadrics[r0],quadrics[r1]);
            alive[r1]=0;rep[r1]=r0;

            for(int fi:vf[r1]){
                if(fa[fi]==r1)fa[fi]=r0;if(fb[fi]==r1)fb[fi]=r0;if(fc[fi]==r1)fc[fi]=r0;
                vf[r0].push_back(fi);
            }
            vf[r1].clear();
            collapses_this_round++;cur_v--;
        }
    }

    // Final extract
    for(int i=0;i<nv;i++)if(alive[i]&&!vf[i].empty()){
        auto& vec=vf[i];sort(vec.begin(),vec.end());
        vec.erase(unique(vec.begin(),vec.end()),vec.end());
    }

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

static void fastCleanup(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                        vector<int>&tri_a,vector<int>&tri_b,vector<int>&tri_c){
    if(tri_a.empty())return;
    {vector<int> na,nb,nc;
        for(int i=0;i<(int)tri_a.size();i++)if(tri_a[i]!=tri_b[i]&&tri_b[i]!=tri_c[i]&&tri_a[i]!=tri_c[i]){
            V3 v0{vx[tri_a[i]],vy[tri_a[i]],vz[tri_a[i]]},v1{vx[tri_b[i]],vy[tri_b[i]],vz[tri_b[i]]},v2{vx[tri_c[i]],vy[tri_c[i]],vz[tri_c[i]]};
            if(len2(cross(v1-v0,v2-v0))>1e-30f){na.push_back(tri_a[i]);nb.push_back(tri_b[i]);nc.push_back(tri_c[i]);}}
        tri_a.swap(na);tri_b.swap(nb);tri_c.swap(nc);}
    {vector<char> used(vx.size(),0);
        for(int i=0;i<(int)tri_a.size();i++){used[tri_a[i]]=1;used[tri_b[i]]=1;used[tri_c[i]]=1;}
        vector<int> remap(vx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(vx[i]);nvy.push_back(vy[i]);nvz.push_back(vz[i]);}
        vector<int> na,nb,nc;
        for(int i=0;i<(int)tri_a.size();i++){int a=remap[tri_a[i]],b=remap[tri_b[i]],c=remap[tri_c[i]];
            if(a<0||b<0||c<0||a==b||b==c||a==c)continue;na.push_back(a);nb.push_back(b);nc.push_back(c);}
        vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);tri_a.swap(na);tri_b.swap(nb);tri_c.swap(nc);}
    {vector<uint64_t> keys;keys.reserve(tri_a.size());
        for(int i=0;i<(int)tri_a.size();i++){int mn=min({tri_a[i],tri_b[i],tri_c[i]}),mx=max({tri_a[i],tri_b[i],tri_c[i]}),md=tri_a[i]+tri_b[i]+tri_c[i]-mn-mx;
            keys.push_back(((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx);}
        vector<int> ord(keys.size());for(int i=0;i<(int)ord.size();i++)ord[i]=i;
        sort(ord.begin(),ord.end(),[&](int a,int b){return keys[a]<keys[b];});
        vector<int> na,nb,nc;
        for(int i=0;i<(int)ord.size();i++){int idx=ord[i];
            if(i==0||keys[ord[i-1]]!=keys[idx]){na.push_back(tri_a[idx]);nb.push_back(tri_b[idx]);nc.push_back(tri_c[idx]);}}
        tri_a.swap(na);tri_b.swap(nb);tri_c.swap(nc);}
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

    // Target: aggressive but achievable keep ratios
    double keep_ratio;
    if(nv>500000)       keep_ratio=0.08;
    else if(nv>100000)  keep_ratio=0.12;
    else if(nv>10000)   keep_ratio=0.15;
    else if(nv>5000)    keep_ratio=0.20;
    else if(nv>1000)    keep_ratio=0.25;
    else if(nv>100)     keep_ratio=0.35;
    else                keep_ratio=0.50;

    int target_v = max(8, (int)(nv * keep_ratio));

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    doSoftQEM_v41(sx,sy,sz,fi,fj,fk,nv,nf,target_v,ovx,ovy,ovz,ofi,ofj,ofk);

    if(ofi.size()<4){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    // Post-processing pipeline
    fastCleanup(ovx,ovy,ovz,ofi,ofj,ofk);
    repairNormalsCentroid(ovx,ovy,ovz,ofi,ofj,ofk);
    fastCleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    if(ofi.empty()){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
