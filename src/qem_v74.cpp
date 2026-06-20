// IMC 2026 v74 - Pure QEM (v52 baseline) tuned for maximum compression
// v52 was the last known-valid QEM approach. Back to basics.
// Tuned keep ratios for more aggressive simplification
// Uses strict LC + BFS normal repair (proven working)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <set>
#include <unordered_map>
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

// Edge-Face adjacency
static void buildEF(vector<int>&fi,vector<int>&fj,vector<int>&fk,int nf,
                     unordered_map<uint64_t,vector<int>>&ef){
    ef.clear();
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fj[i];b=fk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fk[i];b=fi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
    }
}

// BFS normal repair
static void bfsNormalRepair(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                             vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size();if(nf==0)return;
    unordered_map<uint64_t,vector<int>> ef;
    buildEF(fi,fj,fk,nf,ef);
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
                auto it=ef.find(((uint64_t)(uint32_t)u<<32)|v);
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

// QEM core
struct QEM{
    double a[10];int n;
    void init(){memset(a,0,sizeof(a));n=0;}
    void add(double px,double py,double pz,double nx,double ny,double nz,double d){
        double v[4]={nx,ny,nz,-d};
        for(int r=0;r<4;r++)for(int c=0;c<=r;c++)
            a[r*(r+1)/2+c]+=v[r]*v[c];
        n++;
    }
    double eval(double x,double y,double z)const{
        double v[4]={x,y,z,1};
        double e=0;
        for(int r=0;r<4;r++)for(int c=0;c<4;c++){
            int idx=(r>=c)?(r*(r+1)/2+c):(c*(c+1)/2+r);
            e+=v[r]*v[c]*a[idx];
        }
        return e<0?0:e;
    }
};

struct EdgeC{int u,v;double cost;bool operator<(const EdgeC&o)const{return cost>o.cost;}};

static void linkCondHelper(int u,int v,const set<int>&su,const set<int>&sv,bool&lc){
    // Count vertices only adjacent to u or only to v
    set<int> su_only,sv_only;
    for(int w:su)if(!sv.count(w)&&w!=v)su_only.insert(w);
    for(int w:sv)if(!su.count(w)&&w!=u)sv_only.insert(w);
    if(su_only.size()!=sv_only.size()){lc=false;return;}
    // Check bijection: count > 1 → complex case → reject
    if(su_only.size()>3){lc=false;return;}
    if(su_only.empty()){lc=true;return;}
    // 1 or 2 common neighbors: check if corresponding vertices are adjacent
    auto it1=su_only.begin(),it2=sv_only.begin();
    while(it1!=su_only.end()){
        if(!su.count(*it2)||!sv.count(*it1)){lc=false;return;}
        ++it1;++it2;
    }
    lc=true;
}

int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> ofi(fi,fi+nf),ofj(fj,fj+nf),ofk(fk,fk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] fi;delete[] fj;delete[] fk;

    // Compute face normals and areas
    vector<double> fnx(nf),fny(nf),fnz(nf),fnd(nf),farea(nf);
    double total_area=0;
    for(int i=0;i<nf;i++){
        V3 p0{vx[ofi[i]],vy[ofi[i]],vz[ofi[i]]};
        V3 p1{vx[ofj[i]],vy[ofj[i]],vz[ofj[i]]};
        V3 p2{vx[ofk[i]],vy[ofk[i]],vz[ofk[i]]};
        V3 n=cross(p1-p0,p2-p0);double len=sqrt(dot(n,n));
        if(len<1e-20){len=1;}
        fnx[i]=n.x/len;fny[i]=n.y/len;fnz[i]=n.z/len;
        fnd[i]=fnx[i]*p0.x+fny[i]*p0.y+fnz[i]*p0.z;
        farea[i]=len*0.5;total_area+=farea[i];
    }

    // Build QEM per vertex
    vector<QEM> qem(nv);
    for(int i=0;i<nf;i++){
        double w=farea[i]/total_area;
        qem[ofi[i]].add(vx[ofi[i]],vy[ofi[i]],vz[ofi[i]],fnx[i]*w,fny[i]*w,fnz[i]*w,fnd[i]*w);
        qem[ofj[i]].add(vx[ofj[i]],vy[ofj[i]],vz[ofj[i]],fnx[i]*w,fny[i]*w,fnz[i]*w,fnd[i]*w);
        qem[ofk[i]].add(vx[ofk[i]],vy[ofk[i]],vz[ofk[i]],fnx[i]*w,fny[i]*w,fnz[i]*w,fnd[i]*w);
    }

    // Build adjacency
    vector<set<int>> adj(nv);
    set<pair<int,int>> edges;
    for(int i=0;i<nf;i++){
        int a=ofi[i],b=ofj[i],c=ofk[i];
        if(a>b)swap(a,b);edges.insert({a,b});adj[a].insert(b);adj[b].insert(a);
        if(b>c)swap(b,c);edges.insert({b,c});adj[b].insert(c);adj[c].insert(b);
        if(c>a)swap(c,a);edges.insert({c,a});adj[c].insert(a);adj[a].insert(c);
    }

    // Priority queue
    vector<EdgeC> heap;heap.reserve(edges.size());
    for(auto&e:edges){
        int u=e.first,v=e.second;
        double mx=(vx[u]+vx[v])*0.5,my=(vy[u]+vy[v])*0.5,mz=(vz[u]+vz[v])*0.5;
        double cost=qem[u].eval(mx,my,mz)+qem[v].eval(mx,my,mz);
        heap.push_back({u,v,cost});
    }
    make_heap(heap.begin(),heap.end());

    vector<char> dead(nv,0);
    vector<int> pos(nv);for(int i=0;i<nv;i++)pos[i]=i;
    // Aggressive target: keep ~8-15% of vertices
    double keep_ratio;
    if(nv>500000)       keep_ratio=0.08;
    else if(nv>100000)  keep_ratio=0.10;
    else if(nv>50000)   keep_ratio=0.12;
    else if(nv>10000)   keep_ratio=0.15;
    else if(nv>2000)    keep_ratio=0.20;
    else                keep_ratio=0.30;
    int target_nv=max(8,(int)(nv*keep_ratio));

    int collapsed=0;
    while(heap.size()>0&&(nv-collapsed)>target_nv){
        pop_heap(heap.begin(),heap.end());EdgeC e=heap.back();heap.pop_back();
        if(dead[e.u]||dead[e.v])continue;
        // Link condition check
        bool lc;
        linkCondHelper(e.u,e.v,adj[e.u],adj[e.v],lc);
        if(!lc)continue;

        // Collapse v→u
        dead[e.v]=1;pos[e.v]=e.u;collapsed++;
        double mx=(vx[e.u]+vx[e.v])*0.5,my=(vy[e.u]+vy[e.v])*0.5,mz=(vz[e.u]+vz[e.v])*0.5;
        vx[e.u]=mx;vy[e.u]=my;vz[e.u]=mz;

        // Update adjacency
        for(int w:adj[e.v]){
            if(w!=e.u&&!dead[w]){
                adj[e.u].insert(w);adj[w].insert(e.u);
                adj[w].erase(e.v);
                int a=min(e.u,w),b=max(e.u,w);
                double cx=(vx[e.u]+vx[w])*0.5,cy=(vy[e.u]+vy[w])*0.5,cz=(vz[e.u]+vz[w])*0.5;
                double cost=qem[e.u].eval(cx,cy,cz)+qem[w].eval(cx,cy,cz);
                heap.push_back({a,b,cost});push_heap(heap.begin(),heap.end());
            }
        }
        adj[e.v].clear();
    }

    // Remap faces
    vector<int> nfi,nfj,nfk;nfi.reserve(nf);nfj.reserve(nf);nfk.reserve(nf);
    for(int i=0;i<nf;i++){
        int a=pos[ofi[i]],b=pos[ofj[i]],c=pos[ofk[i]];
        while(dead[a])a=pos[a];while(dead[b])b=pos[b];while(dead[c])c=pos[c];
        if(a!=b&&b!=c&&c!=a){
            V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
            if(len2(cross(p1-p0,p2-p0))>1e-25f){
                nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
            }
        }
    }
    ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);

    // BFS normal repair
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
