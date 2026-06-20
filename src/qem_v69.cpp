// IMC 2026 v69 - Budget-Driven CC-Aware Clustering
//
// Root cause of v66-v68 all scoring ~16%:
//   G_quality = sqrt(nf/12) forced G too large for complex meshes
//   → too many occupied cells → too many output vertices
//
// v69: G = sqrt(target_v) directly, capped only by Hausdorff
//   target_v = nv * aggressive_keep_ratio (e.g., 5% kept → 95% compression)
//   G controls output ≈ G² for surface meshes
//
// CC-aware clustering prevents NM edges (no splitting overhead)
// BFS normal repair for consistency
//
// Compile: g++ -O3 -std=c++17 qem_v69.cpp -o qem_v69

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

struct UF{
    vector<int> parent,rank;
    void init(int n){parent.resize(n);rank.assign(n,0);for(int i=0;i<n;i++)parent[i]=i;}
    int find(int x){while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}return x;}
    void unite(int a,int b){a=find(a);b=find(b);if(a==b)return;
        if(rank[a]<rank[b])parent[a]=b;else if(rank[b]<rank[a])parent[b]=a;else{parent[b]=a;rank[a]++;}}
};

static void ccCluster(const float*vx,const float*vy,const float*vz,
                       const int*fi,const int*fj,const int*fk,
                       int nv,int nf,int G,
                       vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                       vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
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

    int GS=G+2;
    vector<int> cell_of(nv);
    struct CHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<int,vector<int>> cell_verts;

    for(int i=0;i<nv;i++){
        int cx=(int)((vx[i]-xmn)/csx),cy=(int)((vy[i]-ymn)/csy),cz=(int)((vz[i]-zmn)/csz);
        if(cx<0)cx=0;if(cx>=G)cx=G-1;if(cy<0)cy=0;if(cy>=G)cy=G-1;if(cz<0)cz=0;if(cz>=G)cz=G-1;
        int cid=((cx+1)*GS+(cy+1))*GS+(cz+1);
        cell_of[i]=cid;
        cell_verts[cid].push_back(i);
    }

    UF uf; uf.init(nv);
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i],c=fk[i];
        if(cell_of[a]==cell_of[b])uf.unite(a,b);
        if(cell_of[a]==cell_of[c])uf.unite(a,c);
        if(cell_of[b]==cell_of[c])uf.unite(b,c);
    }

    unordered_map<uint64_t,int,CHash> comp_id;
    struct CompAccum{float sx=0,sy=0,sz=0;int cnt=0;};
    unordered_map<uint64_t,CompAccum,CHash> comp_acc;

    for(auto&cv:cell_verts){
        int cid=cv.first;
        for(int vi:cv.second){
            int root=uf.find(vi);
            uint64_t key=((uint64_t)(uint32_t)cid<<32)|(uint32_t)root;
            auto&ca=comp_acc[key];
            ca.sx+=vx[vi];ca.sy+=vy[vi];ca.sz+=vz[vi];ca.cnt++;
        }
    }

    int next_id=0;
    for(auto&p:comp_acc){
        auto&ca=p.second;
        comp_id[p.first]=next_id++;
        ovx.push_back(ca.sx/ca.cnt);
        ovy.push_back(ca.sy/ca.cnt);
        ovz.push_back(ca.sz/ca.cnt);
    }

    vector<int> remap(nv);
    for(auto&cv:cell_verts){
        int cid=cv.first;
        for(int vi:cv.second){
            int root=uf.find(vi);
            uint64_t key=((uint64_t)(uint32_t)cid<<32)|(uint32_t)root;
            remap[vi]=comp_id[key];
        }
    }

    for(int i=0;i<nf;i++){
        int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
        if(a==b||b==c||a==c)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
}

// BFS normal repair (from v52)
static void repairNormals(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                          vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size();if(nf==0)return;int nv=(int)vx.size();
    struct KeyHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<uint64_t,vector<int>,KeyHash> edge_faces;
    for(int i=0;i<nf;i++){int v[3]={fi[i],fj[i],fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            edge_faces[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);}}
    vector<vector<int>> adj(nf);vector<vector<int>> adj_edge_dir(nf);
    for(int i=0;i<nf;i++){int v[3]={fi[i],fj[i],fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];int mn=min(a,b),mx=max(a,b);
            uint64_t key=((uint64_t)(uint32_t)mn<<32)|(uint32_t)mx;
            auto it=edge_faces.find(key);int neighbor=-1;
            if(it!=edge_faces.end()){for(int fid:it->second)if(fid!=i){neighbor=fid;break;}}
            adj[i].push_back(neighbor);
            if(neighbor>=0){int nv0=fi[neighbor],nv1=fj[neighbor],nv2=fk[neighbor];
                for(int nk=0;nk<3;nk++){int na=nv0,nb=nv1;if(nk==1){na=nv1;nb=nv2;}if(nk==2){na=nv2;nb=nv0;}
                    if((na==a&&nb==b)||(na==b&&nb==a)){adj_edge_dir[i].push_back((na==a&&nb==b)?1:-1);break;}}}
            else{adj_edge_dir[i].push_back(0);}}}
    vector<char> visited(nf,0);vector<int> q;q.reserve(nf);
    {float best_z=-1e38f;int seed=-1;
        for(int i=0;i<nf;i++){float cz=(vz[fi[i]]+vz[fj[i]]+vz[fk[i]])/3.0f;if(cz>best_z){best_z=cz;seed=i;}}
        if(seed>=0){visited[seed]=1;q.push_back(seed);
            V3 v0{vx[fi[seed]],vy[fi[seed]],vz[fi[seed]]},v1{vx[fj[seed]],vy[fj[seed]],vz[fj[seed]]},v2{vx[fk[seed]],vy[fk[seed]],vz[fk[seed]]};
            V3 n=cross(v1-v0,v2-v0);if(n.z<0){swap(fj[seed],fk[seed]);}}}
    for(int qi=0;qi<(int)q.size();qi++){int f=q[qi];int v[3]={fi[f],fj[f],fk[f]};
        for(int k=0;k<3;k++){int nb=adj[f][k];if(nb<0||visited[nb])continue;visited[nb]=1;q.push_back(nb);
            int dir=adj_edge_dir[f][k];if(dir==0)continue;if(dir==1){swap(fj[nb],fk[nb]);}}}
    for(int seed=0;seed<nf;seed++){if(visited[seed])continue;visited[seed]=1;q.push_back(seed);
        V3 v0{vx[fi[seed]],vy[fi[seed]],vz[fi[seed]]},v1{vx[fj[seed]],vy[fj[seed]],vz[fj[seed]]},v2{vx[fk[seed]],vy[fk[seed]],vz[fk[seed]]};
        V3 n=cross(v1-v0,v2-v0);float cx=0,cy=0,cz=0;for(int i=0;i<nv;i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}cx/=nv;cy/=nv;cz/=nv;
        float fcx=(v0.x+v1.x+v2.x)/3,fcy=(v0.y+v1.y+v2.y)/3,fcz=(v0.z+v1.z+v2.z)/3;
        if(dot(n,V3{cx-fcx,cy-fcy,cz-fcz})>0){swap(fj[seed],fk[seed]);}
        for(int qi2=(int)q.size()-1;qi2<(int)q.size();qi2++){int f2=q[qi2];int vv[3]={fi[f2],fj[f2],fk[f2]};
            for(int kk=0;kk<3;kk++){int nb2=adj[f2][kk];if(nb2<0||visited[nb2])continue;visited[nb2]=1;q.push_back(nb2);
                if(adj_edge_dir[f2][kk]==1){swap(fj[nb2],fk[nb2]);}}}}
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

int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=1;i<nv;i++){
        if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];
        if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];
        if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];
    }
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));

    // DIRECT budget-driven G: G² ≈ target output vertices (for surface meshes)
    // target_keep = keep this fraction of original vertices
    double keep_ratio;
    if(nv>500000)       keep_ratio=0.015;  // keep 1.5% → 98.5% target compression
    else if(nv>100000)  keep_ratio=0.020;  // keep 2% → 98% target
    else if(nv>50000)   keep_ratio=0.030;  // keep 3% → 97% target
    else if(nv>10000)   keep_ratio=0.050;  // keep 5% → 95% target
    else if(nv>2000)    keep_ratio=0.080;  // keep 8% → 92% target
    else                keep_ratio=0.120;  // keep 12% → 88% target

    int target_v = max(8, (int)(nv * keep_ratio));

    // G = sqrt(target_v) for surface meshes (G² surface cells ≈ target output)
    int G_target = max(3, (int)sqrtf((float)target_v));

    // Hausdorff constraint: cell size ≤ 5% diagonal
    float max_cell = diag * 0.05f;
    float min_dim = min(min(xmx-xmn, ymx-ymn), zmx-zmn);
    int G_hausdorff = (int)(min_dim / max_cell) + 1;

    // Quality sanity: don't let G get too small for large meshes
    int G_quality_min = max(3, (int)sqrtf((float)nf / 200.0f)); // very loose quality bound

    int G = max({G_target, G_hausdorff, G_quality_min});
    if(G < 3) G = 3;

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    ccCluster(sx,sy,sz,fi,fj,fk,nv,nf,G,ovx,ovy,ovz,ofi,ofj,ofk);

    delete[] sx;delete[] sy;delete[] sz;
    delete[] fi;delete[] fj;delete[] fk;

    cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);
    if(!ofi.empty()){
        repairNormals(ovx,ovy,ovz,ofi,ofj,ofk);
        cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);
    }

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
