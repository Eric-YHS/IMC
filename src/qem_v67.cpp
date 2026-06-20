// IMC 2026 v67 - Adaptive Vertex Clustering + Optimized Vertex Splitting
//
// v66 success: vertex splitting FIXES NM edges → all cases Accepted (score 16.41)
// v66 failure: low compression from massive vertex splitting on coarse grids
//
// v67 fixes:
//   A. Adaptive G = max(target_G, hausdorff_G, quality_G)
//      quality_G = sqrt(nf / (3*Kmax)) with Kmax=4
//      → ensures average ≤4 faces per edge → limits splitting overhead
//   B. Optimized splitting: pair faces (ceil((k-2)/2) copies instead of k-2)
//   C. More aggressive keep_ratios (quality_G prevents over-coarsening)
//
// Compile: g++ -O3 -std=c++17 qem_v67.cpp -o qem_v67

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

static void vertexCluster(const float*vx,const float*vy,const float*vz,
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

    struct CHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<uint64_t,int,CHash> vcid;vcid.reserve(nv);
    struct CellInfo{float sx=0,sy=0,sz=0;int cnt=0;int new_id=-1;};
    unordered_map<uint64_t,CellInfo,CHash> cells;

    int GS=G+2;
    for(int i=0;i<nv;i++){
        int cx=(int)((vx[i]-xmn)/csx),cy=(int)((vy[i]-ymn)/csy),cz=(int)((vz[i]-zmn)/csz);
        if(cx<0)cx=0;if(cx>=G)cx=G-1;if(cy<0)cy=0;if(cy>=G)cy=G-1;if(cz<0)cz=0;if(cz>=G)cz=G-1;
        uint64_t cid=((uint64_t)(cx+1)*GS+(cy+1))*GS+(cz+1);
        vcid[i]=cid;
        auto&ci=cells[cid];ci.sx+=vx[i];ci.sy+=vy[i];ci.sz+=vz[i];ci.cnt++;
    }

    int next_id=0;
    for(auto&p:cells){auto&ci=p.second;ci.new_id=next_id++;
        ovx.push_back(ci.sx/ci.cnt);ovy.push_back(ci.sy/ci.cnt);ovz.push_back(ci.sz/ci.cnt);}

    for(int i=0;i<nf;i++){
        int a=cells[vcid[fi[i]]].new_id,b=cells[vcid[fj[i]]].new_id,c=cells[vcid[fk[i]]].new_id;
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
}

// Optimized splitting: pair faces to halve copies.
// For edge (u,v) with k>2 faces sorted by area:
//   keep 2 largest on (u,v)
//   for remaining k-2 faces, create ceil((k-2)/2) copies
//   assign 2 faces per copy (paired) → each copy edge has ≤2 faces
static void fixNMBySplitting(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                              vector<int>&fa,vector<int>&fb,vector<int>&fc){
    int nf=(int)fa.size();if(nf==0)return;

    struct CHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<uint64_t,vector<int>,CHash> edge_faces;
    for(int i=0;i<nf;i++){
        int v[3]={fa[i],fb[i],fc[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            edge_faces[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);}
    }

    // Collect NM edges
    vector<pair<uint64_t,vector<int>>> nm_edges;
    for(auto&p:edge_faces)if(p.second.size()>2)nm_edges.push_back({p.first,p.second});
    if(nm_edges.empty())return;

    for(auto&nme:nm_edges){
        auto&faces=nme.second;
        int u=(int)(nme.first>>32),v=(int)(nme.first&0xFFFFFFFFull);
        int k=(int)faces.size();

        // Sort by area (descending)
        vector<pair<float,int>> ranked;ranked.reserve(k);
        for(int fid:faces){
            V3 v0{vx[fa[fid]],vy[fa[fid]],vz[fa[fid]]},
               v1{vx[fb[fid]],vy[fb[fid]],vz[fb[fid]]},
               v2{vx[fc[fid]],vy[fc[fid]],vz[fc[fid]]};
            ranked.push_back({len2(cross(v1-v0,v2-v0)),fid});
        }
        sort(ranked.begin(),ranked.end(),[](auto&x,auto&y){return x.first>y.first;});

        // Keep best 2 on original (u,v)
        // For remaining k-2 faces, create ceil((k-2)/2) copies, 2 faces per copy
        int remaining=k-2;
        int num_copies=(remaining+1)/2; // ceil(k-2)/2
        for(int c=0;c<num_copies;c++){
            float cx=vx[u],cy=vy[u],cz=vz[u];
            int copy_id=(int)vx.size();
            vx.push_back(cx);vy.push_back(cy);vz.push_back(cz);

            // Assign 2 faces to this copy (or 1 if last and odd)
            for(int f=0;f<2;f++){
                int idx=2+c*2+f;
                if(idx>=k)break;
                int fid=ranked[idx].second;
                if(fa[fid]==u)fa[fid]=copy_id;
                else if(fb[fid]==u)fb[fid]=copy_id;
                else if(fc[fid]==u)fc[fid]=copy_id;
            }
        }
    }
}

// BFS normal repair (from v52/v66)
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

    // Target vertex count — more aggressive with Kmax safeguard
    int target_v;
    if(nv>500000)       target_v=max(60,(int)(nv*0.001));
    else if(nv>100000)  target_v=max(40,(int)(nv*0.002));
    else if(nv>50000)   target_v=max(25,(int)(nv*0.003));
    else if(nv>10000)   target_v=max(15,(int)(nv*0.006));
    else if(nv>2000)    target_v=max(8,(int)(nv*0.012));
    else                target_v=max(4,(int)(nv*0.03));

    // A. Target-driven G
    int G_target=max(3,(int)sqrtf((float)target_v*2.5f));

    // B. Hausdorff-driven G (cell size ≤ 5% diagonal)
    float max_cell=diag*0.05f;
    float min_dim=min(min(xmx-xmn,ymx-ymn),zmx-zmn);
    int G_hausdorff=(int)(min_dim/max_cell)+1;

    // C. Quality-driven G: ensures avg ≤4 faces per edge after clustering
    // After clustering, edges ≈ 3*occupied_cells ≈ 3*G² (surface mesh)
    // Each cluster edge gets ≈ nf / (3*G²) faces on average
    // We want nf/(3*G²) ≤ 4 → G ≥ sqrt(nf/12)
    int Kmax=4;
    int G_quality=max(3,(int)sqrtf((float)nf/(3.0f*(float)Kmax)));

    int G=max({G_target,G_hausdorff,G_quality});
    if(G>200)G=200;

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    vertexCluster(sx,sy,sz,fi,fj,fk,nv,nf,G,ovx,ovy,ovz,ofi,ofj,ofk);

    delete[] sx;delete[] sy;delete[] sz;
    delete[] fi;delete[] fj;delete[] fk;

    cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);
    if(!ofi.empty()){
        fixNMBySplitting(ovx,ovy,ovz,ofi,ofj,ofk);
        cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);
        repairNormals(ovx,ovy,ovz,ofi,ofj,ofk);
        cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);
        fixNMBySplitting(ovx,ovy,ovz,ofi,ofj,ofk);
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
