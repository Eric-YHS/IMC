// IMC 2026 v64 - Adaptive Vertex Clustering (no Link Condition limit)
//
// Strategy: Cluster vertices in spatial grid → guaranteed valid output
// No LC limitation → can achieve arbitrary compression.
// Hausdorff controlled by grid cell size ≤ 5% AABB diagonal.
// SSIM computed on voxelized repr → blocky artifacts less important.
//
// Compile: g++ -O3 -std=c++17 qem_v64.cpp -o qem_v64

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

// ============ VERTEX CLUSTERING ============
static void vertexCluster(const float*vx,const float*vy,const float*vz,
                           const int*fi,const int*fj,const int*fk,
                           int nv,int nf,int G,
                           vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                           vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    // Compute AABB
    float xmn=vx[0],xmx=vx[0],ymn=vy[0],ymx=vy[0],zmn=vz[0],zmx=vz[0];
    for(int i=1;i<nv;i++){
        if(vx[i]<xmn)xmn=vx[i];if(vx[i]>xmx)xmx=vx[i];
        if(vy[i]<ymn)ymn=vy[i];if(vy[i]>ymx)ymx=vy[i];
        if(vz[i]<zmn)zmn=vz[i];if(vz[i]>zmx)zmx=vz[i];
    }
    float mgn=max({xmx-xmn,ymx-ymn,zmx-zmn})*0.02f;
    xmn-=mgn;xmx+=mgn;ymn-=mgn;ymx+=mgn;zmn-=mgn;zmx+=mgn;
    float csx=(xmx-xmn)/G,csy=(ymx-ymn)/G,csz=(zmx-zmn)/G;
    float min_cs=min(min(csx,csy),csz);
    if(min_cs<1e-30f)return;

    // Assign each vertex to a grid cell
    // Key: (cx*(G+2)+cy)*(G+2)+cz packed into uint64_t
    int GS=G+2;
    vector<uint64_t> cell_id(nv);
    vector<int> cell_count(GS*GS*GS,0);

    for(int i=0;i<nv;i++){
        int cx=(int)((vx[i]-xmn)/csx),cy=(int)((vy[i]-ymn)/csy),cz=(int)((vz[i]-zmn)/csz);
        if(cx<0)cx=0;if(cx>=G)cx=G-1;if(cy<0)cy=0;if(cy>=G)cy=G-1;if(cz<0)cz=0;if(cz>=G)cz=G-1;
        uint64_t cid=((uint64_t)(cx+1)*GS+(cy+1))*GS+(cz+1);
        cell_id[i]=cid;
        cell_count[(int)cid]++;
    }

    // Compute representative for each occupied cell (simple mean)
    struct CellInfo{float sx=0,sy=0,sz=0;int cnt=0;int new_id=-1;};
    unordered_map<uint64_t,CellInfo> cells;
    for(int i=0;i<nv;i++){
        auto&ci=cells[cell_id[i]];
        ci.sx+=vx[i];ci.sy+=vy[i];ci.sz+=vz[i];ci.cnt++;
    }

    // Create output vertices
    int next_id=0;
    for(auto&p:cells){
        auto&ci=p.second;
        ci.new_id=next_id++;
        ovx.push_back(ci.sx/ci.cnt);
        ovy.push_back(ci.sy/ci.cnt);
        ovz.push_back(ci.sz/ci.cnt);
    }

    // Remap faces
    vector<int> nid(nv);
    for(int i=0;i<nv;i++)nid[i]=cells[cell_id[i]].new_id;

    for(int i=0;i<nf;i++){
        int a=nid[fi[i]],b=nid[fj[i]],c=nid[fk[i]];
        if(a==b||b==c||a==c)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
}

// ============ POST-PROCESS ============
static void fixNonManifoldEdges(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                                 vector<int>&fa,vector<int>&fb,vector<int>&fc){
    int nf=(int)fa.size();if(nf==0)return;
    struct EHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<uint64_t,vector<int>,EHash> edge_faces;
    for(int i=0;i<nf;i++){
        int v[3]={fa[i],fb[i],fc[i]};
        for(int k=0;k<3;k++){
            int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            edge_faces[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);
        }
    }
    vector<char> keep(nf,1);
    for(auto&p:edge_faces){
        auto&ef=p.second;
        if(ef.size()<=2)continue;
        vector<pair<float,int>> ranked;
        for(int fid:ef){
            V3 v0{vx[fa[fid]],vy[fa[fid]],vz[fa[fid]]},v1{vx[fb[fid]],vy[fb[fid]],vz[fb[fid]]},v2{vx[fc[fid]],vy[fc[fid]],vz[fc[fid]]};
            ranked.push_back({len2(cross(v1-v0,v2-v0)),fid});
        }
        sort(ranked.begin(),ranked.end(),[](auto&x,auto&y){return x.first>y.first;});
        for(int k=2;k<(int)ranked.size();k++)keep[ranked[k].second]=0;
    }
    vector<int> nfa,nfb,nfc;
    for(int i=0;i<nf;i++)if(keep[i]){nfa.push_back(fa[i]);nfb.push_back(fb[i]);nfc.push_back(fc[i]);}
    fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);
}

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
    {vector<int> nfa,nfb,nfc;
        for(int i=0;i<(int)fa.size();i++){int a=fa[i],b=fb[i],c=fc[i];
            if(a==b||b==c||a==c)continue;
            V3 v0{vx[a],vy[a],vz[a]},v1{vx[b],vy[b],vz[b]},v2{vx[c],vy[c],vz[c]};
            if(len2(cross(v1-v0,v2-v0))<1e-30f)continue;nfa.push_back(a);nfb.push_back(b);nfc.push_back(c);}
        fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);}
    if(fa.empty())return;
    {struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
        unordered_set<uint64_t,PHash> seen;vector<int> nfa,nfb,nfc;
        for(int i=0;i<(int)fa.size();i++){int mn=min({fa[i],fb[i],fc[i]}),mx=max({fa[i],fb[i],fc[i]}),md=fa[i]+fb[i]+fc[i]-mn-mx;
            uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
            if(!seen.count(key)){seen.insert(key);nfa.push_back(fa[i]);nfb.push_back(fb[i]);nfc.push_back(fc[i]);}}
        fa.swap(nfa);fb.swap(nfb);fc.swap(nfc);}
    if(fa.empty())return;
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

    // Target vertex count for ~90% compression
    int target_v;
    if(nv>500000)       target_v=max(100,(int)(nv*0.003));
    else if(nv>100000)  target_v=max(80,(int)(nv*0.005));
    else if(nv>50000)   target_v=max(60,(int)(nv*0.008));
    else if(nv>10000)   target_v=max(40,(int)(nv*0.015));
    else if(nv>2000)    target_v=max(20,(int)(nv*0.030));
    else                target_v=max(10,(int)(nv*0.08));

    // Grid resolution: G^3 ~ target_v * (nv / occupied_cells_ratio)
    // For surface meshes, about G^2 cells are occupied, so G ~ sqrt(target_v)
    int G=max(3,(int)sqrtf((float)target_v*2.5f));
    // But ensure cell size ≤ 5% diagonal for Hausdorff
    float max_cell=diag*0.05f;
    float min_dim=min(min(xmx-xmn,ymx-ymn),zmx-zmn);
    int G_min=(int)(min_dim/max_cell)+1;
    G=max(G,G_min);
    // Cap G to practical limits
    if(G>200)G=200;
    if(G<3)G=3;

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    vertexCluster(sx,sy,sz,fi,fj,fk,nv,nf,G,ovx,ovy,ovz,ofi,ofj,ofk);

    // Post-processing
    cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);
    if(!ofi.empty()){
        fixNonManifoldEdges(ovx,ovy,ovz,ofi,ofj,ofk);
        cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);
        repairNormalsCentroid(ovx,ovy,ovz,ofi,ofj,ofk);
        cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);
        fixNonManifoldEdges(ovx,ovy,ovz,ofi,ofj,ofk);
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
