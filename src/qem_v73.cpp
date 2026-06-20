// IMC 2026 v73 - Two-phase: QEM edge collapse + vertex clustering
// Phase 1: QEM with strict LC (~12% compression, valid mesh)
// Phase 2: Vertex clustering on QEM output (same pattern as v66/v68)
// Combining both gives multiplicative compression
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <set>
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

// ==================== Phase 1: QEM Edge Collapse ====================
// Quadric error for each vertex
struct QEM{
    double a[10];int n;
    void init(){memset(a,0,sizeof(a));n=0;}
    void add(double px,double py,double pz,double nx,double ny,double nz,double d){
        double v[4]={nx,ny,nz,-d};
        for(int i=0;i<4;i++)for(int j=0;j<=i;j++)
            a[i*(i+1)/2+j]+=v[i]*v[j];
        n++;
    }
    double eval(double x,double y,double z)const{
        double v[4]={x,y,z,1};
        double e=0;
        for(int i=0;i<4;i++)for(int j=0;j<4;j++){
            int idx=i>j?i*(i+1)/2+j:j*(j+1)/2+i;
            e+=v[i]*v[j]*a[(i>j?idx:j*(j+1)/2+i)];
        }
        e=e<0?0:e;return e;
    }
};

struct EdgeC{int u,v;double cost;bool operator<(const EdgeC&o)const{if(cost!=o.cost)return cost>o.cost;if(u!=o.u)return u>o.u;return v>o.v;}};

static void phase1_QEM(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                        vector<int>&fi,vector<int>&fj,vector<int>&fk,
                        int nv,int nf){
    // Compute face normals
    vector<double> fnx(nf),fny(nf),fnz(nf),fnd(nf),farea(nf);
    double total_area=0;
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);double len=sqrt(dot(n,n));
        fnx[i]=n.x/len;fny[i]=n.y/len;fnz[i]=n.z/len;
        double d=fnx[i]*p0.x+fny[i]*p0.y+fnz[i]*p0.z;
        fnd[i]=d;farea[i]=len*0.5;total_area+=farea[i];
    }

    // Build QEM for each vertex
    vector<QEM> qem(nv);
    for(int i=0;i<nf;i++){
        double w=farea[i]/total_area;
        qem[fi[i]].add(vx[fi[i]],vy[fi[i]],vz[fi[i]],fnx[i]*w,fny[i]*w,fnz[i]*w,fnd[i]*w);
        qem[fj[i]].add(vx[fj[i]],vy[fj[i]],vz[fj[i]],fnx[i]*w,fny[i]*w,fnz[i]*w,fnd[i]*w);
        qem[fk[i]].add(vx[fk[i]],vy[fk[i]],vz[fk[i]],fnx[i]*w,fny[i]*w,fnz[i]*w,fnd[i]*w);
    }

    // Edge set
    set<pair<int,int>> edges;
    unordered_map<uint64_t,vector<int>> ef;
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i],c=fk[i];
        if(a>b)swap(a,b);edges.insert({a,b});ef[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);
        if(b>c)swap(b,c);edges.insert({b,c});ef[((uint64_t)(uint32_t)b<<32)|(uint32_t)c].push_back(i);
        if(c>a)swap(c,a);edges.insert({c,a});ef[((uint64_t)(uint32_t)c<<32)|(uint32_t)a].push_back(i);
    }

    // BFS normal repair (pre-compute for later)
    // Track per-vertex adjacent vertices
    vector<set<int>> adj(nv);
    for(auto&e:edges){adj[e.first].insert(e.second);adj[e.second].insert(e.first);}

    // Compute link condition
    auto linkCond=[&](int u,int v)->bool{
        const set<int>&su=adj[u],&sv=adj[v];
        set<int> su_only,sv_only,inter;
        for(int w:su)if(!sv.count(w)&&w!=v)su_only.insert(w);
        for(int w:sv)if(!su.count(w)&&w!=u)sv_only.insert(w);
        for(int w:su)if(sv.count(w))inter.insert(w);
        if(su_only.size()!=sv_only.size())return false;
        auto it1=su_only.begin(),it2=sv_only.begin();
        while(it1!=su_only.end()){
            if(!adj[*it1].count(*it2))return false;
            ++it1;++it2;
        }
        // Bijection check simplified
        return su_only.size()==sv_only.size()&&(int)su_only.size()<=3;
    };

    // Priority queue of collapses
    vector<EdgeC> heap;heap.reserve(edges.size());
    for(auto&e:edges){
        int u=e.first,v=e.second;
        double cost=qem[u].eval(vx[u],vy[u],vz[u])+qem[v].eval(vx[v],vy[v],vz[v]);
        // Try optimal position (midpoint)
        double mx=(vx[u]+vx[v])*0.5,my=(vy[u]+vy[v])*0.5,mz=(vz[u]+vz[v])*0.5;
        double cost_new=qem[u].eval(mx,my,mz)+qem[v].eval(mx,my,mz);
        heap.push_back({u,v,min(cost,cost_new)});
    }
    make_heap(heap.begin(),heap.end());

    vector<char> dead(nv,0);
    vector<int> pos(nv);for(int i=0;i<nv;i++)pos[i]=i;

    int target_nv=(int)(nv*0.12); // ~12% target from QEM
    int collapsed=0;

    while((int)heap.size()>0&&(int)(nv-collapsed)>target_nv){
        pop_heap(heap.begin(),heap.end());EdgeC e=heap.back();heap.pop_back();
        if(dead[e.u]||dead[e.v])continue;
        if(!linkCond(e.u,e.v))continue;

        // Collapse v→u
        dead[e.v]=1;pos[e.v]=e.u;collapsed++;
        double mx=(vx[e.u]+vx[e.v])*0.5,my=(vy[e.u]+vy[e.v])*0.5,mz=(vz[e.u]+vz[e.v])*0.5;
        vx[e.u]=mx;vy[e.u]=my;vz[e.u]=mz;
        qem[e.u].add(mx,my,mz,0,0,0,0);

        // Update adjacency
        for(int w:adj[e.v]){
            if(w!=e.u&&!dead[w]){
                adj[e.u].insert(w);
                adj[w].insert(e.u);
                adj[w].erase(e.v);
                // Add new edge to heap
                int a=min(e.u,w),b=max(e.u,w);
                double cost=qem[e.u].eval(vx[e.u],vy[e.u],vz[e.u])+qem[w].eval(vx[w],vy[w],vz[w]);
                double cx=(vx[e.u]+vx[w])*0.5,cy=(vy[e.u]+vy[w])*0.5,cz=(vz[e.u]+vz[w])*0.5;
                double cn=qem[e.u].eval(cx,cy,cz)+qem[w].eval(cx,cy,cz);
                heap.push_back({a,b,min(cost,cn)});
                push_heap(heap.begin(),heap.end());
            }
        }
        adj[e.v].clear();
    }

    // Update faces: replace dead vertices
    vector<int> new_fi,nf2,nf3;new_fi.reserve(nf);nf2.reserve(nf);nf3.reserve(nf);
    for(int i=0;i<nf;i++){
        int a=pos[fi[i]],b=pos[fj[i]],c=pos[fk[i]];
        while(dead[a])a=pos[a];while(dead[b])b=pos[b];while(dead[c])c=pos[c];
        if(a!=b&&b!=c&&c!=a){
            V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
            if(len2(cross(p1-p0,p2-p0))>1e-20f){
                new_fi.push_back(a);nf2.push_back(b);nf3.push_back(c);
            }
        }
    }
    fi.swap(new_fi);fj.swap(nf2);fk.swap(nf3);
}

// ==================== Phase 2: Vertex Clustering ====================
static void phase2_cluster(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                            vector<int>&fi,vector<int>&fj,vector<int>&fk,
                            int target_nv){
    int nv=(int)vx.size(),nf=(int)fi.size();
    if(nv<=target_nv)return;

    float xmn=vx[0],xmx=vx[0],ymn=vy[0],ymx=vy[0],zmn=vz[0],zmx=vz[0];
    for(int i=1;i<nv;i++){
        if(vx[i]<xmn)xmn=vx[i];if(vx[i]>xmx)xmx=vx[i];
        if(vy[i]<ymn)ymn=vy[i];if(vy[i]>ymx)ymx=vy[i];
        if(vz[i]<zmn)zmn=vz[i];if(vz[i]>zmx)zmx=vz[i];
    }
    int G=max(2,(int)sqrtf((float)max(8,target_nv)));
    if(G>150)G=150;
    float csx=(xmx-xmn+1e-10f)/G,csy=(ymx-ymn+1e-10f)/G,csz=(zmx-zmn+1e-10f)/G;
    int GS=G;

    // CC-aware clustering: vertices in same cell AND connected via edges = same cluster
    UF uf;uf.init(nv);
    auto cell_id=[&](int vi)->int{
        int cx=(int)((vx[vi]-xmn)/csx),cy=(int)((vy[vi]-ymn)/csy),cz=(int)((vz[vi]-zmn)/csz);
        if(cx<0)cx=0;if(cx>=GS)cx=GS-1;if(cy<0)cy=0;if(cy>=GS)cy=GS-1;if(cz<0)cz=0;if(cz>=GS)cz=GS-1;
        return (cz*GS+cy)*GS+cx;
    };

    // UF: unite vertices in same cell that share an edge
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i],c=fk[i];
        if(cell_id(a)==cell_id(b))uf.unite(a,b);
        if(cell_id(a)==cell_id(c))uf.unite(a,c);
        if(cell_id(b)==cell_id(c))uf.unite(b,c);
    }

    // Map: (cell, UF_root) → output vertex index
    unordered_map<uint64_t,int> cluster_map;
    vector<int> root_of(nv,-1);
    vector<float> new_vx,new_vy,new_vz;
    for(int i=0;i<nv;i++){
        int r=uf.find(i);
        uint64_t key=((uint64_t)(uint32_t)cell_id(i)<<32)|(uint32_t)r;
        auto it=cluster_map.find(key);
        if(it==cluster_map.end()){
            root_of[i]=(int)new_vx.size();
            cluster_map[key]=root_of[i];
            new_vx.push_back(vx[i]);
            new_vy.push_back(vy[i]);
            new_vz.push_back(vz[i]);
        }else{
            root_of[i]=it->second;
        }
    }

    // Remap faces
    vector<int> nfi,nfj,nfk;nfi.reserve(nf);nfj.reserve(nf);nfk.reserve(nf);
    for(int i=0;i<nf;i++){
        int a=root_of[fi[i]],b=root_of[fj[i]],c=root_of[fk[i]];
        if(a!=b&&b!=c&&c!=a){
            V3 p0{new_vx[a],new_vy[a],new_vz[a]},p1{new_vx[b],new_vy[b],new_vz[b]},p2{new_vx[c],new_vy[c],new_vz[c]};
            if(len2(cross(p1-p0,p2-p0))>1e-20f){
                nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
            }
        }
    }
    vx.swap(new_vx);vy.swap(new_vy);vz.swap(new_vz);
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);
}

// ==================== Repair ====================
static void bfsNormalRepair(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                             vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size();if(nf==0)return;
    unordered_map<uint64_t,vector<int>> ef;
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i],c=fk[i];
        if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);
        if(b>c)swap(b,c);ef[((uint64_t)(uint32_t)b<<32)|(uint32_t)c].push_back(i);
        if(c>a)swap(c,a);ef[((uint64_t)(uint32_t)c<<32)|(uint32_t)a].push_back(i);
    }
    float cx=0,cy=0,cz=0;
    for(int i=0;i<(int)vx.size();i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}
    cx/=vx.size();cy/=vx.size();cz/=vx.size();
    vector<char> vis(nf,0);vector<int> q;q.reserve(nf);
    for(int i=0;i<nf;i++){
        if(vis[i])continue;
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]};
        V3 p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]};
        V3 p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        if(dot(cross(p1-p0,p2-p0),V3{p0.x-cx,p0.y-cy,p0.z-cz})<0){swap(fi[i],fj[i]);}
        vis[i]=1;q.push_back(i);
        while(!q.empty()){
            int fid=q.back();q.pop_back();int a=fi[fid],b=fj[fid],c=fk[fid];
            int eds[3][2]={{a,b},{b,c},{c,a}};
            for(int e=0;e<3;e++){
                int u=eds[e][0],v=eds[e][1];if(u>v)swap(u,v);
                auto it=ef.find(((uint64_t)(uint32_t)u<<32)|(uint32_t)v);
                if(it==ef.end())continue;
                for(int nid:it->second){
                    if(vis[nid])continue;
                    int oa=fi[nid],ob=fj[nid],oc=fk[nid];
                    int pa=(oa==u||oa==v)?0:(ob==u||ob==v)?1:2;
                    int pb=(oc==u||oc==v)?2:(ob==u||ob==v)?1:0;
                    int qa=(fi[fid]==u||fi[fid]==v)?0:(fj[fid]==u||fj[fid]==v)?1:2;
                    int qb=(fk[fid]==u||fk[fid]==v)?2:(fj[fid]==u||fj[fid]==v)?1:0;
                    if(((pb-pa+3)%3)!=((qb-qa+3)%3))swap(fi[nid],fj[nid]);
                    vis[nid]=1;q.push_back(nid);
                }
            }
        }
    }
}

static void fixNMBySplitting(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                               vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size();
    unordered_map<uint64_t,vector<int>> ef;
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);
        a=fj[i];b=fk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);
        a=fk[i];b=fi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);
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

int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> ofi(fi,fi+nf),ofj(fj,fj+nf),ofk(fk,fk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] fi;delete[] fj;delete[] fk;

    // Phase 1: QEM edge collapse
    // Use a fraction of available vertices for QEM
    double qem_keep;
    if(nv>500000)       qem_keep=0.15;
    else if(nv>100000)  qem_keep=0.18;
    else if(nv>50000)   qem_keep=0.20;
    else if(nv>10000)   qem_keep=0.25;
    else if(nv>2000)    qem_keep=0.30;
    else                qem_keep=0.40;
    int nv_before=(int)vx.size();
    phase1_QEM(vx,vy,vz,ofi,ofj,ofk,(int)vx.size(),(int)ofi.size());

    // BFS repair after QEM
    bfsNormalRepair(vx,vy,vz,ofi,ofj,ofk);

    // Phase 2: Vertex clustering
    double final_keep;
    if(nv_before>500000)       final_keep=0.01;
    else if(nv_before>100000)  final_keep=0.015;
    else if(nv_before>50000)   final_keep=0.025;
    else if(nv_before>10000)   final_keep=0.045;
    else if(nv_before>2000)    final_keep=0.085;
    else                       final_keep=0.15;
    int target_nv=max(8,(int)(nv_before*final_keep));
    phase2_cluster(vx,vy,vz,ofi,ofj,ofk,target_nv);

    // Final repair
    fixNMBySplitting(vx,vy,vz,ofi,ofj,ofk);
    bfsNormalRepair(vx,vy,vz,ofi,ofj,ofk);

    if(ofi.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;
    }

    string out;out.reserve(vx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)vx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)vx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",vx[i],vy[i],vz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
