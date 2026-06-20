// IMC 2026 v56 - Greedy Edge Collapse: shortest-edge-first + LC
//
// Key insight: QEM error ordering may limit compression. Try collapsing
// shortest edges first (minimizes geometric change per collapse), using
// Link Condition as the only topological constraint.
//
// Strategy:
// 1. Compute all edge lengths, push to heap (shortest first)
// 2. Greedy collapse: shortest edge → check LC → accept/reject
// 3. After each collapse, update neighbor edges with new lengths
// 4. Post-process: centroid normal repair + cleanup
// 5. Progressive: continue until no more valid edges
//
// Compile: g++ -O3 -std=c++17 qem_v56.cpp -o qem_v56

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

// ============ SHORTEST-EDGE-FIRST COLLAPSE ============
static void doShortestEdgeQEM(float*sx,float*sy,float*sz,int*sfi,int*sfj,int*sfk,
                               int nv,int nf,
                               vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                               vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    if(nv<=4){
        for(int i=0;i<nv;i++){ovx.push_back(sx[i]);ovy.push_back(sy[i]);ovz.push_back(sz[i]);}
        for(int i=0;i<nf;i++){ofi.push_back(sfi[i]);ofj.push_back(sfj[i]);ofk.push_back(sfk[i]);}
        return;
    }

    vector<float> wx(sx,sx+nv),wy(sy,sy+nv),wz(sz,sz+nv);
    vector<int> fa(sfi,sfi+nf),fb(sfj,sfj+nf),fc(sfk,sfk+nf);
    vector<int> alive(nv,1),rep(nv);for(int i=0;i<nv;i++)rep[i]=i;
    auto find_rep=[&](int x)->int{while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}return x;};
    vector<vector<int>> vf_vec(nv);vector<unordered_set<int>> vf_set(nv);
    for(int i=0;i<nf;i++){vf_vec[sfi[i]].push_back(i);vf_set[sfi[i]].insert(i);vf_vec[sfj[i]].push_back(i);vf_set[sfj[i]].insert(i);vf_vec[sfk[i]].push_back(i);vf_set[sfk[i]].insert(i);}

    // Heap: shortest edge first
    struct HE{float len;int a,b;};
    vector<HE> heap;heap.reserve(nf*2);
    unordered_set<uint64_t> in_heap;
    auto edge_len=[&](int a,int b)->float{
        float dx=wx[a]-wx[b],dy=wy[a]-wy[b],dz=wz[a]-wz[b];
        return dx*dx+dy*dy+dz*dz; // squared length
    };
    auto push_edge=[&](int a,int b){
        if(a==b)return;if(a>b)swap(a,b);
        uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
        if(in_heap.count(key))return;in_heap.insert(key);
        float elen=edge_len(a,b);
        heap.push_back({elen,a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.len>y.len;});
    };

    for(int i=0;i<nf;i++){int v[3]={sfi[i],sfj[i],sfk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
            if(!in_heap.count(key)){in_heap.insert(key);
                heap.push_back({edge_len(a,b),a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.len>y.len;});}}
    }

    vector<char> sf_mark(nf,0);vector<int> sf_vec,sn_vec,nb_vec;
    int cur_v=nv,iters=0;
    int max_iter=nv>500000?min(nv*80,50000000):min(nv*30,15000000);
    int total_collapses=0;

    while(cur_v>4&&!heap.empty()&&iters<max_iter){iters++;
        pop_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.len>y.len;});HE top=heap.back();heap.pop_back();
        int r0=find_rep(top.a),r1=find_rep(top.b);
        if(r0==r1||!alive[r0]||!alive[r1])continue;
        if(r0>r1)swap(r0,r1);

        // Find shared faces
        sf_vec.clear();const auto&vfs0=vf_set[r0],&vfs1=vf_set[r1];
        if(vf_vec[r0].size()<vf_vec[r1].size())
            for(int fi:vf_vec[r0])if(vfs1.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        else
            for(int fi:vf_vec[r1])if(vfs0.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        sn_vec.clear();
        for(int fi:sf_vec){int v[3]={fa[fi],fb[fi],fc[fi]};
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r!=r0&&r!=r1)sn_vec.push_back(r);}}
        sort(sn_vec.begin(),sn_vec.end());sn_vec.erase(unique(sn_vec.begin(),sn_vec.end()),sn_vec.end());

        // Link Condition: |sn| == |sf|
        if((int)sn_vec.size()!=(int)sf_vec.size()){for(int fi:sf_vec)sf_mark[fi]=0;continue;}

        // Accept collapse: use midpoint for shortest-edge
        float tx=(wx[r0]+wx[r1])*0.5f,ty=(wy[r0]+wy[r1])*0.5f,tz=(wz[r0]+wz[r1])*0.5f;
        wx[r0]=tx;wy[r0]=ty;wz[r0]=tz;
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
        cur_v--;total_collapses++;
    }

    // Extract surviving geometry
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

    vector<float> ovx,ovy,ovz;vector<int> ofa,ofb,ofc;
    doShortestEdgeQEM(sx,sy,sz,fi,fj,fk,nv,nf,ovx,ovy,ovz,ofa,ofb,ofc);

    cleanupMesh(ovx,ovy,ovz,ofa,ofb,ofc);
    repairNormalsCentroid(ovx,ovy,ovz,ofa,ofb,ofc);
    cleanupMesh(ovx,ovy,ovz,ofa,ofb,ofc);

    if(ofa.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;
    }

    string out;out.reserve(ovx.size()*40+ofa.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofa.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofa.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofa[i]+1,ofb[i]+1,ofc[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
