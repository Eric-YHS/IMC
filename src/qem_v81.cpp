// IMC 2026 v81 - Simple clustering + edge-length collapse + NM repair
// Stage 1: G=20 simple clustering (Hausdorff bounded)
// Stage 2: Edge-length-based progressive vertex merging (Union-Find)
// Stage 3: NM face deletion + BFS normal repair + cleanup
// Target: significantly fewer vertices than clustering alone
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cfloat>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <queue>
#include <functional>
using namespace std;

struct V3{float x,y,z;};
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V3 operator+(V3 a,V3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
inline V3 operator*(V3 a,float s){return {a.x*s,a.y*s,a.z*s};}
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

// Edge-to-face map
struct KH{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};

// v52-style BFS normal repair
static void bfsNormals(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                        vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size(),nv=(int)vx.size();if(nf==0)return;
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

// NM face deletion (edges with >2 faces)
static void deleteNMfaces(vector<int>&fi,vector<int>&fj,vector<int>&fk,
                           const vector<float>&vx,const vector<float>&vy,const vector<float>&vz){
    int nf=(int)fi.size();if(nf==0)return;
    unordered_map<uint64_t,vector<int>,KH> ef;
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fj[i];b=fk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fk[i];b=fi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
    }
    vector<char> keep(nf,1);
    for(int iter=0;iter<5;iter++){
        ef.clear();
        for(int i=0;i<nf;i++)if(keep[i]){
            int a=fi[i],b=fj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
            a=fj[i];b=fk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
            a=fk[i];b=fi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        }
        bool changed=false;
        for(auto&kv:ef){
            if(kv.second.size()<=2)continue;
            vector<pair<float,int>> rk;
            for(int fid:kv.second){
                V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]};
                V3 p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]};
                V3 p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
                rk.emplace_back(-len2(cross(p1-p0,p2-p0)),fid);
            }
            sort(rk.begin(),rk.end());
            for(int k=2;k<(int)rk.size();k++){keep[rk[k].second]=0;changed=true;}
        }
        if(!changed)break;
    }
    vector<int> nfi,nfj,nfk;nfi.reserve(nf);nfj.reserve(nf);nfk.reserve(nf);
    for(int i=0;i<nf;i++)if(keep[i]){nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);
}

// Cleanup
static void cleanup(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                    vector<int>&fi,vector<int>&fj,vector<int>&fk){
    {vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int a=fi[i],b=fj[i],c=fk[i];
        if(a==b||b==c||a==c)continue;
        V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    if(fi.empty())return;
    {unordered_set<uint64_t,KH> seen;vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int mn=min({fi[i],fj[i],fk[i]}),mx=max({fi[i],fj[i],fk[i]});
        int md=fi[i]+fj[i]+fk[i]-mn-mx;uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(!seen.count(key)){seen.insert(key);nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    {vector<char> used(vx.size(),0);for(int i=0;i<(int)fi.size();i++){used[fi[i]]=1;used[fj[i]]=1;used[fk[i]]=1;}
    vector<int> remap(vx.size(),-1);vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(vx[i]);nvy.push_back(vy[i]);nvz.push_back(vz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=1;i<nv;i++){
        if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];
        if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];
        if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];
    }

    // Stage 1: Simple clustering with G=20
    int G=20;
    float csx=(xmx-xmn+1e-10f)/G,csy=(ymx-ymn+1e-10f)/G,csz=(zmx-zmn+1e-10f)/G;
    vector<int> cell_rep(G*G*G,-1);
    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    for(int i=0;i<nv;i++){
        int cx=(int)((sx[i]-xmn)/csx),cy=(int)((sy[i]-ymn)/csy),cz=(int)((sz[i]-zmn)/csz);
        if(cx<0)cx=0;if(cx>=G)cx=G-1;if(cy<0)cy=0;if(cy>=G)cy=G-1;if(cz<0)cz=0;if(cz>=G)cz=G-1;
        int ci=(cz*G+cy)*G+cx;
        if(cell_rep[ci]<0){cell_rep[ci]=(int)ovx.size();ovx.push_back(sx[i]);ovy.push_back(sy[i]);ovz.push_back(sz[i]);}
    }
    vector<int> nid(nv);
    for(int i=0;i<nv;i++){
        int cx=(int)((sx[i]-xmn)/csx),cy=(int)((sy[i]-ymn)/csy),cz=(int)((sz[i]-zmn)/csz);
        if(cx<0)cx=0;if(cx>=G)cx=G-1;if(cy<0)cy=0;if(cy>=G)cy=G-1;if(cz<0)cz=0;if(cz>=G)cz=G-1;
        nid[i]=cell_rep[(cz*G+cy)*G+cx];
    }
    for(int i=0;i<nf;i++){
        int a=nid[ifi[i]],b=nid[ifj[i]],c=nid[ifk[i]];
        if(a==b||b==c||a==c)continue;
        V3 p0{ovx[a],ovy[a],ovz[a]},p1{ovx[b],ovy[b],ovz[b]},p2{ovx[c],ovy[c],ovz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // Stage 2: Edge-length-based vertex merging (Union-Find)
    int no=(int)ovx.size(),mo=(int)ofi.size();

    // Build edge list from faces
    unordered_map<uint64_t,int,KH> edge_count;
    for(int i=0;i<mo;i++){
        int a=ofi[i],b=ofj[i];if(a>b)swap(a,b);uint64_t k=((uint64_t)(uint32_t)a<<32)|b;edge_count[k]++;
        a=ofj[i];b=ofk[i];if(a>b)swap(a,b);k=((uint64_t)(uint32_t)a<<32)|b;edge_count[k]++;
        a=ofk[i];b=ofi[i];if(a>b)swap(a,b);k=((uint64_t)(uint32_t)a<<32)|b;edge_count[k]++;
    }

    // Vertex adjacency
    vector<vector<int>> vadj(no);
    for(auto&kv:edge_count){
        int a=(int)(kv.first>>32),b=(int)(kv.first&0xFFFFFFFF);
        vadj[a].push_back(b);vadj[b].push_back(a);
    }

    // Union-Find with edge-length priority
    vector<int> parent(no);
    for(int i=0;i<no;i++)parent[i]=i;
    function<int(int)> uf_find=[&](int x)->int{return parent[x]==x?x:parent[x]=uf_find(parent[x]);};

    // Heap: (edge_length_squared, a, b)
    using EdgeT=tuple<float,int,int>;
    priority_queue<EdgeT,vector<EdgeT>,greater<EdgeT>> heap;
    unordered_set<uint64_t,KH> in_heap;
    for(auto&kv:edge_count){
        int a=(int)(kv.first>>32),b=(int)(kv.first&0xFFFFFFFF);
        float d2=len2(V3{ovx[a]-ovx[b],ovy[a]-ovy[b],ovz[a]-ovz[b]});
        in_heap.insert(kv.first);
        heap.emplace(d2,a,b);
    }

    vector<char> alive(no,1);
    int current=no, target=400, max_iter=8000;
    int merges=0;
    float max_d2=0; // track max edge length used

    while(current>target && !heap.empty() && merges<max_iter){
        auto [d2,a,b]=heap.top();heap.pop();
        int ra=uf_find(a),rb=uf_find(b);
        if(!alive[ra]||!alive[rb]||ra==rb)continue;

        // Merge rb into ra (midpoint)
        ovx[ra]=(ovx[ra]+ovx[rb])*0.5f;
        ovy[ra]=(ovy[ra]+ovy[rb])*0.5f;
        ovz[ra]=(ovz[ra]+ovz[rb])*0.5f;

        parent[rb]=ra;
        alive[rb]=0;
        current--;
        merges++;
        if(d2>max_d2)max_d2=d2;

        // Push edges from rb's neighbors
        for(int nb:vadj[rb]){
            int nb_root=uf_find(nb);
            if(!alive[nb_root]||nb_root==ra)continue;
            int mn=min(ra,nb_root),mx=max(ra,nb_root);
            uint64_t nk=((uint64_t)(uint32_t)mn<<32)|mx;
            if(in_heap.count(nk))continue;
            in_heap.insert(nk);
            float nd2=len2(V3{ovx[ra]-ovx[nb_root],ovy[ra]-ovy[nb_root],ovz[ra]-ovz[nb_root]});
            heap.emplace(nd2,ra,nb_root);
        }
    }

    // Compact vertices
    vector<int> remap(no,-1);
    vector<float> nvx,nvy,nvz;
    for(int i=0;i<no;i++){
        int r=uf_find(i);
        if(alive[r] && r==i){ // representative
            remap[i]=(int)nvx.size();
            nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);
        }
    }
    for(int i=0;i<no;i++){
        int r=uf_find(i);
        remap[i]=remap[uf_find(i)];
    }

    // Remap faces
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        V3 p0{nvx[a],nvy[a],nvz[a]},p1{nvx[b],nvy[b],nvz[b]},p2{nvx[c],nvy[c],nvz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
    }
    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);
    ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);

    // Stage 3: Repair
    deleteNMfaces(ofi,ofj,ofk,ovx,ovy,ovz);
    bfsNormals(ovx,ovy,ovz,ofi,ofj,ofk);
    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    fprintf(stderr,"v81: input %d/%d -> cluster %d -> merge -> %d/%d (merges=%d)\n",
            nv,nf,no,(int)ovx.size(),(int)ofi.size(),merges);

    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
