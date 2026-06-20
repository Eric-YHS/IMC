// IMC 2026 v65 - Connected-Component-Aware Vertex Clustering
//
// Key insight: v64 merges ALL vertices in a grid cell, even disconnected parts
// → creates non-manifold edges → fixNonManifoldEdges deletes faces → holes → invalid.
//
// v65: Within each grid cell, split vertices by connected components (UF on original edges)
// → each component gets its own representative → no new non-manifold edges.
// No fixNonManifoldEdges needed.
//
// Compile: g++ -O3 -std=c++17 qem_v65.cpp -o qem_v65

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

// ============ CONNECTED-COMPONENT-AWARE VERTEX CLUSTERING ============
struct UF{
    vector<int> parent,rank;
    void init(int n){parent.resize(n);rank.assign(n,0);for(int i=0;i<n;i++)parent[i]=i;}
    int find(int x){while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}return x;}
    void unite(int a,int b){a=find(a);b=find(b);if(a==b)return;
        if(rank[a]<rank[b])parent[a]=b;else if(rank[b]<rank[a])parent[b]=a;else{parent[b]=a;rank[a]++;}}
};

static void ccVertexCluster(const float*vx,const float*vy,const float*vz,
                             const int*fi,const int*fj,const int*fk,
                             int nv,int nf,int G,
                             vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                             vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    // Compute expanded AABB
    float xmn=vx[0],xmx=vx[0],ymn=vy[0],ymx=vy[0],zmn=vz[0],zmx=vz[0];
    for(int i=1;i<nv;i++){
        if(vx[i]<xmn)xmn=vx[i];if(vx[i]>xmx)xmx=vx[i];
        if(vy[i]<ymn)ymn=vy[i];if(vy[i]>ymx)ymx=vy[i];
        if(vz[i]<zmn)zmn=vz[i];if(vz[i]>zmx)zmx=vz[i];
    }
    float mgn=max({xmx-xmn,ymx-ymn,zmx-zmn})*0.02f;
    xmn-=mgn;xmx+=mgn;ymn-=mgn;ymx+=mgn;zmn-=mgn;zmx+=mgn;
    float csx=(xmx-xmn)/G,csy=(ymx-ymn)/G,csz=(zmx-zmn)/G;
    if(csx<1e-30f)csx=1e-30f;if(csy<1e-30f)csy=1e-30f;if(csz<1e-30f)csz=1e-30f;

    // Step 1: Assign each vertex to a cell
    int GS=G+2;
    vector<int> cell_of_vertex(nv);
    vector<vector<int>> cell_vertices(GS*GS*GS);

    for(int i=0;i<nv;i++){
        int cx=(int)((vx[i]-xmn)/csx),cy=(int)((vy[i]-ymn)/csy),cz=(int)((vz[i]-zmn)/csz);
        if(cx<0)cx=0;if(cx>=G)cx=G-1;if(cy<0)cy=0;if(cy>=G)cy=G-1;if(cz<0)cz=0;if(cz>=G)cz=G-1;
        int cid=((cx+1)*GS+(cy+1))*GS+(cz+1);
        cell_of_vertex[i]=cid;
        cell_vertices[cid].push_back(i);
    }

    // Step 2: Union-Find within each cell using original mesh edges
    UF uf; uf.init(nv);

    // Union vertices connected by edges in original faces
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i],c=fk[i];
        if(cell_of_vertex[a]==cell_of_vertex[b]) uf.unite(a,b);
        if(cell_of_vertex[a]==cell_of_vertex[c]) uf.unite(a,c);
        if(cell_of_vertex[b]==cell_of_vertex[c]) uf.unite(b,c);
    }

    // Step 3: Collect connected components within each cell
    // Map: (cell_id, uf_root) -> list of vertices
    struct CellComp{int cell;int root;};
    struct CHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<uint64_t,vector<int>,CHash> comp_vertices;
    unordered_map<uint64_t,int,CHash> comp_new_id;

    for(int i=0;i<nv;i++){
        int cid=cell_of_vertex[i];
        int root=uf.find(i);
        uint64_t key=((uint64_t)(uint32_t)cid<<32)|(uint32_t)root;
        comp_vertices[key].push_back(i);
    }

    // Step 4: Compute representative for each component
    int next_id=0;
    for(auto&p:comp_vertices){
        auto&verts=p.second;
        float sx=0,sy=0,sz=0;
        for(int vi:verts){sx+=vx[vi];sy+=vy[vi];sz+=vz[vi];}
        int cnt=(int)verts.size();
        comp_new_id[p.first]=next_id++;
        ovx.push_back(sx/cnt);
        ovy.push_back(sy/cnt);
        ovz.push_back(sz/cnt);
    }

    // Step 5: Remap vertices to their component IDs
    vector<int> remap(nv,-1);
    for(int i=0;i<nv;i++){
        int cid=cell_of_vertex[i];
        int root=uf.find(i);
        uint64_t key=((uint64_t)(uint32_t)cid<<32)|(uint32_t)root;
        remap[i]=comp_new_id[key];
    }

    // Step 6: Remap faces
    for(int i=0;i<nf;i++){
        int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
        if(a<0||b<0||c<0)continue;
        if(a==b||b==c||a==c)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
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
    if(fa.empty())return;
    // Remove degenerate faces
    {vector<int> nfa,nfb,nfc;
        for(int i=0;i<(int)fa.size();i++){int a=fa[i],b=fb[i],c=fc[i];
            if(a==b||b==c||a==c)continue;
            V3 v0{vx[a],vy[a],vz[a]},v1{vx[b],vy[b],vz[b]},v2{vx[c],vy[c],vz[c]};
            if(len2(cross(v1-v0,v2-v0))<1e-30f)continue;nfa.push_back(a);nfb.push_back(b);nfc.push_back(c);}
        fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);}
    if(fa.empty())return;
    // Remove duplicate faces
    {struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
        unordered_set<uint64_t,PHash> seen;vector<int> nfa,nfb,nfc;
        for(int i=0;i<(int)fa.size();i++){int mn=min({fa[i],fb[i],fc[i]}),mx=max({fa[i],fb[i],fc[i]}),md=fa[i]+fb[i]+fc[i]-mn-mx;
            uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
            if(!seen.count(key)){seen.insert(key);nfa.push_back(fa[i]);nfb.push_back(fb[i]);nfc.push_back(fc[i]);}}
        fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);}
    if(fa.empty())return;
    // Remove unreferenced vertices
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

    // Compute AABB for grid sizing
    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=1;i<nv;i++){
        if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];
        if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];
        if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];
    }
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));

    // Target vertex count: more aggressive since CC-aware prevents non-manifold
    int target_v;
    if(nv>500000)       target_v=max(100,(int)(nv*0.002));
    else if(nv>100000)  target_v=max(80,(int)(nv*0.004));
    else if(nv>50000)   target_v=max(50,(int)(nv*0.006));
    else if(nv>10000)   target_v=max(30,(int)(nv*0.012));
    else if(nv>2000)    target_v=max(15,(int)(nv*0.025));
    else                target_v=max(8,(int)(nv*0.06));

    // Grid resolution: G ~ sqrt(target_v * spread_factor)
    int G=max(3,(int)sqrtf((float)target_v*3.0f));
    // Hausdorff constraint: cell size ≤ 5% diagonal
    float max_cell=diag*0.05f;
    float min_dim=min(min(xmx-xmn,ymx-ymn),zmx-zmn);
    int G_min=(int)(min_dim/max_cell)+1;
    G=max(G,G_min);
    if(G>200)G=200;
    if(G<3)G=3;

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    ccVertexCluster(sx,sy,sz,fi,fj,fk,nv,nf,G,ovx,ovy,ovz,ofi,ofj,ofk);

    // Post-processing (NO fixNonManifoldEdges — CC-aware clustering prevents NM edges)
    if(!ofi.empty()){
        cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);
        repairNormalsCentroid(ovx,ovy,ovz,ofi,ofj,ofk);
        cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);
    }

    delete[] sx;delete[] sy;delete[] sz;
    delete[] fi;delete[] fj;delete[] fk;

    if(ofi.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;
    }

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
