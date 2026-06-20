// IMC 2026 v83 - Direct edge-length merge on original mesh
// Sort all edges by length, merge closest pairs first
// Constraint: only merge within diag*0.005 (0.5% AABB) per step
// Chain of ≤10 merges keeps Hausdorff ≤ 5% AABB
// No grid, no LC — direct vertex subset selection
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
#include <functional>
using namespace std;

struct V3{float x,y,z;};
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

struct KH{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};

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
        float fcx=(vx[fi[seed2]]+vx[fj[seed2]]+vx[fk[seed2]])/3,fcy=(vy[fi[seed2]]+vy[fj[seed2]]+vy[fk[seed2]])/3,fcz=(vz[fi[seed2]]+vz[fj[seed2]]+vz[fk[seed2]])/3;
        V3 v0{vx[fi[seed2]],vy[fi[seed2]],vz[fi[seed2]]},v1{vx[fj[seed2]],vy[fj[seed2]],vz[fj[seed2]]},v2{vx[fk[seed2]],vy[fk[seed2]],vz[fk[seed2]]};
        if(dot(cross(v1-v0,v2-v0),V3{cx-fcx,cy-fcy,cz-fcz})>0){swap(fj[seed2],fk[seed2]);}
        for(int qi2=(int)q.size()-1;qi2<(int)q.size();qi2++){int f2=q[qi2];int vv[3]={fi[f2],fj[f2],fk[f2]};
            for(int kk=0;kk<3;kk++){int nb2=adj[f2][kk];if(nb2<0||vis[nb2])continue;vis[nb2]=1;q.push_back(nb2);
                if(adj_dir[f2][kk]==1){swap(fj[nb2],fk[nb2]);}}}}
}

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
                V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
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

    // Compute AABB, diag, merge limit
    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=1;i<nv;i++){
        if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];
        if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];
        if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];
    }
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float merge_dist=diag*0.005f; // 0.5% per step → safe for chain of 10
    float merge_dist2=merge_dist*merge_dist;

    // Build edge list from faces
    unordered_map<uint64_t,int,KH> edge_count;
    for(int i=0;i<nf;i++){
        int a=ifi[i],b=ifj[i];if(a>b)swap(a,b);edge_count[((uint64_t)(uint32_t)a<<32)|b]++;
        a=ifj[i];b=ifk[i];if(a>b)swap(a,b);edge_count[((uint64_t)(uint32_t)a<<32)|b]++;
        a=ifk[i];b=ifi[i];if(a>b)swap(a,b);edge_count[((uint64_t)(uint32_t)a<<32)|b]++;
    }

    // Sort edges by length
    struct Edge{float d2;int a,b;};
    vector<Edge> edges;edges.reserve(edge_count.size());
    V3*orig=(V3*)malloc(nv*sizeof(V3));
    for(int i=0;i<nv;i++)orig[i]={sx[i],sy[i],sz[i]};
    for(auto&kv:edge_count){
        int a=(int)(kv.first>>32),b=(int)(kv.first&0xFFFFFFFF);
        float d2=len2(orig[a]-orig[b]);
        if(d2<=merge_dist2)edges.push_back({d2,a,b});
    }
    sort(edges.begin(),edges.end(),[](const Edge&x,const Edge&y){return x.d2<y.d2;});

    // Union-Find merge
    vector<int> parent(nv);for(int i=0;i<nv;i++)parent[i]=i;
    function<int(int)> find=[&](int x)->int{return parent[x]==x?x:parent[x]=find(parent[x]);};

    // Track: for each group, the max distance from group rep to any member
    // Since we use SUBSET positions (always keep rep position), we maintain Hausdorff per-group
    vector<float> max_dist(nv,0); // max dist from rep's current position to any group member

    int merges=0;
    for(auto&e:edges){
        int ra=find(e.a),rb=find(e.b);
        if(ra==rb)continue;

        // Check: if we merge rb→ra, would the max distance exceed merge_dist?
        // New max_dist for group would be max(max_dist[ra], max_dist[rb], |pos[ra]-pos[rb]|)
        float d2_ab=len2(orig[ra]-orig[rb]);
        float new_max_d2=max({max_dist[ra],max_dist[rb],d2_ab});
        if(new_max_d2>merge_dist2)continue;

        // Merge rb into ra (keep ra's position)
        parent[rb]=ra;
        max_dist[ra]=new_max_d2;
        merges++;
    }

    free(orig);

    // Compact vertices
    vector<int> remap(nv,-1);
    vector<float> ovx,ovy,ovz;
    for(int i=0;i<nv;i++){
        int r=find(i);
        if(parent[r]==r&&remap[r]<0){ // representative, not yet assigned
            remap[r]=(int)ovx.size();
            ovx.push_back(sx[r]);ovy.push_back(sy[r]);ovz.push_back(sz[r]);
        }
    }
    for(int i=0;i<nv;i++){
        int r=find(i);
        if(parent[r]!=r)remap[i]=remap[r];
    }

    // Remap faces
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++){
        int a=remap[ifi[i]],b=remap[ifj[i]],c=remap[ifk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        V3 p0{ovx[a],ovy[a],ovz[a]},p1{ovx[b],ovy[b],ovz[b]},p2{ovx[c],ovy[c],ovz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    deleteNMfaces(ofi,ofj,ofk,ovx,ovy,ovz);
    bfsNormals(ovx,ovy,ovz,ofi,ofj,ofk);
    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    fprintf(stderr,"v83: input %d/%d -> merge -> %d/%d (merges=%d, limit=%.6f)\n",
            nv,nf,(int)ovx.size(),(int)ofi.size(),merges,merge_dist);

    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
