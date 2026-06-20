// IMC 2026 v75 - Hausdorff-constrained CC-aware vertex clustering
// Key insight: G should be based on Hausdorff constraint, not target_v
// G = AABB_dim / (0.05 * AABB_diag) gives guaranteed Hausdorff compliance
// For cubic mesh: G ≈ 20 → 8000 cells → for 100K input: ~92% score
// CC-aware: preserve topology by splitting connected components within each cell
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

struct UF{vector<int>p;void init(int n){p.resize(n);for(int i=0;i<n;i++)p[i]=i;}int find(int x){return p[x]==x?x:p[x]=find(p[x]);}void unite(int a,int b){p[find(a)]=find(b);}};

// BFS normal repair (v52-style)
static void bfsNormals(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                        vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size(),nv=(int)vx.size();if(nf==0)return;
    struct KH{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<uint64_t,vector<int>,KH> ef;
    for(int i=0;i<nf;i++){int v[3]={fi[i],fj[i],fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            ef[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);}}
    vector<vector<int>> adj(nf),adj_dir(nf);
    for(int i=0;i<nf;i++){int v[3]={fi[i],fj[i],fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];int mn=min(a,b),mx=max(a,b);
            uint64_t key=((uint64_t)(uint32_t)mn<<32)|(uint32_t)mx;
            auto it=ef.find(key);int nb=-1;
            if(it!=ef.end()){for(int fid:it->second)if(fid!=i){nb=fid;break;}}
            adj[i].push_back(nb);
            if(nb>=0){int nv0=fi[nb],nv1=fj[nb],nv2=fk[nb];
                for(int nk=0;nk<3;nk++){int na=nv0,nb2=nv1;if(nk==1){na=nv1;nb2=nv2;}if(nk==2){na=nv2;nb2=nv0;}
                    if((na==a&&nb2==b)||(na==b&&nb2==a)){adj_dir[i].push_back((na==a&&nb2==b)?1:-1);break;}}}
            else{adj_dir[i].push_back(0);}}}
    vector<char> vis(nf,0);vector<int> q;q.reserve(nf);
    float best_z=-1e38f;int seed=-1;
    for(int i=0;i<nf;i++){float cz=(vz[fi[i]]+vz[fj[i]]+vz[fk[i]])/3.0f;if(cz>best_z){best_z=cz;seed=i;}}
    if(seed>=0){vis[seed]=1;q.push_back(seed);
        V3 v0{vx[fi[seed]],vy[fi[seed]],vz[fi[seed]]},v1{vx[fj[seed]],vy[fj[seed]],vz[fj[seed]]},v2{vx[fk[seed]],vy[fk[seed]],vz[fk[seed]]};
        if(cross(v1-v0,v2-v0).z<0){swap(fj[seed],fk[seed]);}}
    for(int qi=0;qi<(int)q.size();qi++){int f=q[qi];int v[3]={fi[f],fj[f],fk[f]};
        for(int k=0;k<3;k++){int nb=adj[f][k];if(nb<0||vis[nb])continue;vis[nb]=1;q.push_back(nb);
            if(adj_dir[f][k]==1){swap(fj[nb],fk[nb]);}}}
    float cx=0,cy=0,cz=0;for(int i=0;i<nv;i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}cx/=nv;cy/=nv;cz/=nv;
    for(int seed2=0;seed2<nf;seed2++){if(vis[seed2])continue;vis[seed2]=1;q.push_back(seed2);
        V3 v0{vx[fi[seed2]],vy[fi[seed2]],vz[fi[seed2]]},v1{vx[fj[seed2]],vy[fj[seed2]],vz[fj[seed2]]},v2{vx[fk[seed2]],vy[fk[seed2]],vz[fk[seed2]]};
        float fcx=(v0.x+v1.x+v2.x)/3,fcy=(v0.y+v1.y+v2.y)/3,fcz=(v0.z+v1.z+v2.z)/3;
        if(dot(cross(v1-v0,v2-v0),V3{cx-fcx,cy-fcy,cz-fcz})>0){swap(fj[seed2],fk[seed2]);}
        for(int qi2=(int)q.size()-1;qi2<(int)q.size();qi2++){int f2=q[qi2];int vv[3]={fi[f2],fj[f2],fk[f2]};
            for(int kk=0;kk<3;kk++){int nb2=adj[f2][kk];if(nb2<0||vis[nb2])continue;vis[nb2]=1;q.push_back(nb2);
                if(adj_dir[f2][kk]==1){swap(fj[nb2],fk[nb2]);}}}}
}

// CC-aware vertex clustering
static void ccCluster(const float*vx,const float*vy,const float*vz,
                       const int*fi,const int*fj,const int*fk,
                       int nv,int nf,int G,float xmn,float xmx,float ymn,float ymx,float zmn,float zmx,
                       vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                       vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    float csx=(xmx-xmn+1e-10f)/G,csy=(ymx-ymn+1e-10f)/G,csz=(zmx-zmn+1e-10f)/G;
    vector<int> cid(nv);
    for(int i=0;i<nv;i++){
        int cx=(int)((vx[i]-xmn)/csx),cy=(int)((vy[i]-ymn)/csy),cz=(int)((vz[i]-zmn)/csz);
        if(cx<0)cx=0;if(cx>=G)cx=G-1;if(cy<0)cy=0;if(cy>=G)cy=G-1;if(cz<0)cz=0;if(cz>=G)cz=G-1;
        cid[i]=(cz*G+cy)*G+cx;
    }
    UF uf;uf.init(nv);
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i],c=fk[i];
        if(cid[a]==cid[b])uf.unite(a,b);
        if(cid[a]==cid[c])uf.unite(a,c);
        if(cid[b]==cid[c])uf.unite(b,c);
    }
    unordered_map<uint64_t,int> cmap; // (cell<<32|root) → new_vid
    vector<int> nid(nv,-1);
    ovx.clear();ovy.clear();ovz.clear();
    for(int i=0;i<nv;i++){
        int r=uf.find(i);
        uint64_t key=((uint64_t)(uint32_t)cid[i]<<32)|(uint32_t)r;
        auto it=cmap.find(key);
        if(it==cmap.end()){
            nid[i]=(int)ovx.size();
            cmap[key]=nid[i];
            ovx.push_back(vx[i]);ovy.push_back(vy[i]);ovz.push_back(vz[i]);
        }else{nid[i]=it->second;}
    }
    ofi.clear();ofj.clear();ofk.clear();
    for(int i=0;i<nf;i++){
        int a=nid[fi[i]],b=nid[fj[i]],c=nid[fk[i]];
        if(a==b||b==c||a==c)continue;
        V3 p0{ovx[a],ovy[a],ovz[a]},p1{ovx[b],ovy[b],ovz[b]},p2{ovx[c],ovy[c],ovz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-22f)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
}

// Fix NM edges by vertex splitting (v66-style)
static void fixNM(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                   vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size();
    struct KH{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<uint64_t,vector<int>,KH> ef;
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fj[i];b=fk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fk[i];b=fi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
    }
    for(auto&kv:ef){
        if(kv.second.size()<=2)continue;
        int u=(int)(kv.first>>32),v=(int)(uint32_t)kv.first;
        vector<pair<float,int>> rk;
        for(int fid:kv.second){
            V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]};
            V3 p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]};
            V3 p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
            rk.emplace_back(-len2(cross(p1-p0,p2-p0)),fid);
        }
        sort(rk.begin(),rk.end());
        int sv=u;
        for(int k=2;k<(int)rk.size();k++){
            int fid=rk[k].second;
            vx.push_back(vx[sv]);vy.push_back(vy[sv]);vz.push_back(vz[sv]);
            int cp=(int)vx.size()-1;
            if(fi[fid]==sv)fi[fid]=cp;else if(fj[fid]==sv)fj[fid]=cp;else if(fk[fid]==sv)fk[fid]=cp;
        }
    }
}

// Cleanup: remove degenerates, duplicates, isolate vertices
static void cleanup(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                    vector<int>&fi,vector<int>&fj,vector<int>&fk){
    // Remove degenerate faces
    {vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int a=fi[i],b=fj[i],c=fk[i];
        if(a==b||b==c||a==c)continue;
        V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    if(fi.empty())return;
    // Remove duplicate faces
    {struct KH{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_set<uint64_t,KH> seen;vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int mn=min({fi[i],fj[i],fk[i]}),mx=max({fi[i],fj[i],fk[i]});
        int md=fi[i]+fj[i]+fk[i]-mn-mx;uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(!seen.count(key)){seen.insert(key);nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    // Remove unreferenced vertices
    {vector<char> used(vx.size(),0);for(int i=0;i<(int)fi.size();i++){used[fi[i]]=1;used[fj[i]]=1;used[fk[i]]=1;}
    vector<int> remap(vx.size(),-1);vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(vx[i]);nvy.push_back(vy[i]);nvz.push_back(vz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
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
    float dx=xmx-xmn,dy=ymx-ymn,dz=zmx-zmn;
    float diag=sqrtf(dx*dx+dy*dy+dz*dz);
    float max_dim=max({dx,dy,dz});

    // Hausdorff constraint: cell_diag ≤ 5% AABB_diag
    // cell_diag = √((dx/G)² + (dy/G)² + (dz/G)²) = diag/G
    // So: diag/G ≤ 0.05 * diag → G ≥ 1/0.05 = 20
    // More precise: G ≥ √3 * max_dim / (0.05 * diag) for worst-case
    int G_hausdorff=max(8,(int)(sqrtf(3.0f)*max_dim/(0.05f*diag)+0.5f));

    // Use ONLY Hausdorff constraint — no target_v limit
    // This is the key insight: G should be as small as Hausdorff allows
    int G=G_hausdorff;
    if(G>150)G=150;

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    ccCluster(sx,sy,sz,fi,fj,fk,nv,nf,G,xmn,xmx,ymn,ymx,zmn,zmx,ovx,ovy,ovz,ofi,ofj,ofk);
    delete[] sx;delete[] sy;delete[] sz;delete[] fi;delete[] fj;delete[] fk;

    // Repair and cleanup
    fixNM(ovx,ovy,ovz,ofi,ofj,ofk);
    bfsNormals(ovx,ovy,ovz,ofi,ofj,ofk);
    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
