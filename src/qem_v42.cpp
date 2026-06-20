// IMC 2026 v42 - Vertex Clustering + Union-Find Non-Manifold Split
//
// Strategy:
// 1. Vertex clustering on fine grid → aggressive compression
// 2. Detect non-manifold vertices: for each vertex, group its incident
//    faces by whether they share another vertex → connected components
// 3. Split non-manifold vertices: keep component 0 at original vertex,
//    create copies for components 1..N
// 4. Split uses Union-Find (simpler, less error-prone than BFS)
// 5. Normal repair + cleanup
//
// Key improvement over v37: UF-based face component detection
// instead of BFS with edge_to_face map
//
// Compile: g++ -O3 -std=c++17 qem_v42.cpp -o qem_v42

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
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

struct KeyHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};

// Vertex clustering on grid
static void vertexClustering(
    const float*vx,const float*vy,const float*vz,
    const int*fi,const int*fj,const int*fk,
    int nv,int nf,int r,
    vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
    vector<int>&ofi,vector<int>&ofj,vector<int>&ofk)
{
    float xmin=vx[0],xmax=vx[0],ymin=vy[0],ymax=vy[0],zmin=vz[0],zmax=vz[0];
    for(int i=1;i<nv;i++){
        if(vx[i]<xmin)xmin=vx[i];if(vx[i]>xmax)xmax=vx[i];
        if(vy[i]<ymin)ymin=vy[i];if(vy[i]>ymax)ymax=vy[i];
        if(vz[i]<zmin)zmin=vz[i];if(vz[i]>zmax)zmax=vz[i];
    }
    float dx=max(xmax-xmin,1e-10f),dy=max(ymax-ymin,1e-10f),dz=max(zmax-zmin,1e-10f);
    float margin=max({dx,dy,dz})*0.02f;
    xmin-=margin;xmax+=margin;ymin-=margin;ymax+=margin;zmin-=margin;zmax+=margin;
    dx=xmax-xmin;dy=ymax-ymin;dz=zmax-zmin;

    float cw=dx/r,ch=dy/r,cd=dz/r;

    struct CellInfo{int cnt=0;float sx=0,sy=0,sz=0;};
    unordered_map<uint64_t,CellInfo,KeyHash> cell_data;

    for(int i=0;i<nv;i++){
        int cx=(int)((vx[i]-xmin)/cw),cy=(int)((vy[i]-ymin)/ch),cz=(int)((vz[i]-zmin)/cd);
        if(cx<0)cx=0;if(cx>=r)cx=r-1;if(cy<0)cy=0;if(cy>=r)cy=r-1;if(cz<0)cz=0;if(cz>=r)cz=r-1;
        uint64_t key=((uint64_t)(uint32_t)cx<<40)|((uint64_t)(uint32_t)cy<<20)|(uint32_t)cz;
        auto& entry=cell_data[key];
        entry.cnt++;entry.sx+=vx[i];entry.sy+=vy[i];entry.sz+=vz[i];
    }

    unordered_map<uint64_t,int,KeyHash> cell_to_v;
    for(auto& p:cell_data){
        float mx=p.second.sx/p.second.cnt,my=p.second.sy/p.second.cnt,mz=p.second.sz/p.second.cnt;
        int vid=(int)ovx.size();
        ovx.push_back(mx);ovy.push_back(my);ovz.push_back(mz);
        cell_to_v[p.first]=vid;
    }

    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i],c=fk[i];
        int cxa=(int)((vx[a]-xmin)/cw),cya=(int)((vy[a]-ymin)/ch),cza=(int)((vz[a]-zmin)/cd);
        int cxb=(int)((vx[b]-xmin)/cw),cyb=(int)((vy[b]-ymin)/ch),czb=(int)((vz[b]-zmin)/cd);
        int cxc=(int)((vx[c]-xmin)/cw),cyc=(int)((vy[c]-ymin)/ch),czc=(int)((vz[c]-zmin)/cd);
        if(cxa<0)cxa=0;if(cxa>=r)cxa=r-1;if(cya<0)cya=0;if(cya>=r)cya=r-1;if(cza<0)cza=0;if(cza>=r)cza=r-1;
        if(cxb<0)cxb=0;if(cxb>=r)cxb=r-1;if(cyb<0)cyb=0;if(cyb>=r)cyb=r-1;if(czb<0)czb=0;if(czb>=r)czb=r-1;
        if(cxc<0)cxc=0;if(cxc>=r)cxc=r-1;if(cyc<0)cyc=0;if(cyc>=r)cyc=r-1;if(czc<0)czc=0;if(czc>=r)czc=r-1;

        uint64_t ka=((uint64_t)(uint32_t)cxa<<40)|((uint64_t)(uint32_t)cya<<20)|(uint32_t)cza;
        uint64_t kb=((uint64_t)(uint32_t)cxb<<40)|((uint64_t)(uint32_t)cyb<<20)|(uint32_t)czb;
        uint64_t kc=((uint64_t)(uint32_t)cxc<<40)|((uint64_t)(uint32_t)cyc<<20)|(uint32_t)czc;

        auto ita=cell_to_v.find(ka),itb=cell_to_v.find(kb),itc=cell_to_v.find(kc);
        if(ita==cell_to_v.end()||itb==cell_to_v.end()||itc==cell_to_v.end())continue;
        int na=ita->second,nb=itb->second,nc=itc->second;
        if(na==nb||nb==nc||na==nc)continue;
        ofi.push_back(na);ofj.push_back(nb);ofk.push_back(nc);
    }
}

// Union-Find for face component detection
struct UF{
    vector<int> p;
    UF(int n){p.resize(n);for(int i=0;i<n;i++)p[i]=i;}
    int find(int x){while(p[x]!=x){p[x]=p[p[x]];x=p[x];}return x;}
    void unite(int a,int b){a=find(a);b=find(b);if(a!=b)p[a]=b;}
};

// Split non-manifold vertices using UF-based face component detection
static void splitNonManifold_v2(
    vector<float>&vx,vector<float>&vy,vector<float>&vz,
    vector<int>&tri_a,vector<int>&tri_b,vector<int>&tri_c)
{
    int nv=(int)vx.size(),nf=(int)tri_a.size();
    if(nf==0)return;

    // Build vertex→face lists
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){
        vf[tri_a[i]].push_back(i);
        vf[tri_b[i]].push_back(i);
        vf[tri_c[i]].push_back(i);
    }

    int new_verts=0;

    for(int vid=0;vid<nv;vid++){
        auto& flist=vf[vid];
        if((int)flist.size()<=1)continue;

        // Map: other_vertex → list of local face indices in flist
        // This groups faces that share an edge at vertex vid
        unordered_map<int,vector<int>,KeyHash> ov2faces;

        for(int fi:flist){
            int a=tri_a[fi],b=tri_b[fi],c=tri_c[fi];
            if(a!=vid)ov2faces[a].push_back(fi);
            if(b!=vid)ov2faces[b].push_back(fi);
            if(c!=vid)ov2faces[c].push_back(fi);
        }

        // Union-Find on flist indices
        int fn=(int)flist.size();
        UF uf(fn);

        // Build mapping: face → index in flist
        unordered_map<int,int,KeyHash> face_to_idx;
        for(int i=0;i<fn;i++)face_to_idx[flist[i]]=i;

        // For each other vertex that has >=2 faces, union those faces
        for(auto& p:ov2faces){
            auto& faces=p.second;
            for(int k=1;k<(int)faces.size();k++){
                int i0=face_to_idx[faces[0]];
                int ik=face_to_idx[faces[k]];
                uf.unite(i0,ik);
            }
        }

        // Group by UF component
        vector<int> comp_id(fn,-1);
        int ncomps=0;
        vector<int> comp_first; // first face in each component

        for(int i=0;i<fn;i++){
            int r=uf.find(i);
            if(comp_id[r]<0){
                comp_id[r]=ncomps++;
                comp_first.push_back(flist[i]);
            }
        }

        if(ncomps<=1)continue;

        // Build component → face list mapping
        vector<vector<int>> comp_faces(ncomps);
        for(int i=0;i<fn;i++){
            int c=comp_id[uf.find(i)];
            comp_faces[c].push_back(flist[i]);
        }

        // Keep largest component at vid, create copies for others
        int best_c=0;
        for(int c=1;c<ncomps;c++){
            if(comp_faces[c].size()>comp_faces[best_c].size())best_c=c;
        }
        if(best_c!=0){
            swap(comp_faces[0],comp_faces[best_c]);
            swap(comp_first[0],comp_first[best_c]);
        }

        // Create new vertices for components 1..
        vector<int> comp_vid(ncomps);
        comp_vid[0]=vid;
        for(int c=1;c<ncomps;c++){
            int new_v=(int)vx.size();
            vx.push_back(vx[vid]);
            vy.push_back(vy[vid]);
            vz.push_back(vz[vid]);
            comp_vid[c]=new_v;
            new_verts++;
        }

        // Remap faces in non-primary components
        for(int c=1;c<ncomps;c++){
            int new_v=comp_vid[c];
            for(int fi:comp_faces[c]){
                if(tri_a[fi]==vid)tri_a[fi]=new_v;
                if(tri_b[fi]==vid)tri_b[fi]=new_v;
                if(tri_c[fi]==vid)tri_c[fi]=new_v;
            }
        }
    }
}

// Centroid normal repair
static void repairNormalsCentroid(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                                   vector<int>&tri_a,vector<int>&tri_b,vector<int>&tri_c){
    int nv=(int)vx.size(),nf=(int)tri_a.size();
    if(nv==0||nf==0)return;
    float cx=0,cy=0,cz=0;
    for(int i=0;i<nv;i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}
    cx/=nv;cy/=nv;cz/=nv;
    for(int i=0;i<nf;i++){
        float fcx=(vx[tri_a[i]]+vx[tri_b[i]]+vx[tri_c[i]])/3.0f;
        float fcy=(vy[tri_a[i]]+vy[tri_b[i]]+vy[tri_c[i]])/3.0f;
        float fcz=(vz[tri_a[i]]+vz[tri_b[i]]+vz[tri_c[i]])/3.0f;
        V3 n=cross(V3{vx[tri_b[i]]-vx[tri_a[i]],vy[tri_b[i]]-vy[tri_a[i]],vz[tri_b[i]]-vz[tri_a[i]]},
                   V3{vx[tri_c[i]]-vx[tri_b[i]],vy[tri_c[i]]-vy[tri_b[i]],vz[tri_c[i]]-vz[tri_b[i]]});
        if(dot(n,V3{fcx-cx,fcy-cy,fcz-cz})>0){swap(tri_b[i],tri_c[i]);}
    }
}

// Fast cleanup
static void fastCleanup(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                        vector<int>&tri_a,vector<int>&tri_b,vector<int>&tri_c){
    if(tri_a.empty())return;
    // Zero-area removal
    {vector<int> na,nb,nc;
        for(int i=0;i<(int)tri_a.size();i++)if(tri_a[i]!=tri_b[i]&&tri_b[i]!=tri_c[i]&&tri_a[i]!=tri_c[i]){
            V3 v0{vx[tri_a[i]],vy[tri_a[i]],vz[tri_a[i]]},v1{vx[tri_b[i]],vy[tri_b[i]],vz[tri_b[i]]},v2{vx[tri_c[i]],vy[tri_c[i]],vz[tri_c[i]]};
            if(len2(cross(v1-v0,v2-v0))>1e-30f){na.push_back(tri_a[i]);nb.push_back(tri_b[i]);nc.push_back(tri_c[i]);}}
        tri_a.swap(na);tri_b.swap(nb);tri_c.swap(nc);}
    // Orphan removal
    {vector<char> used(vx.size(),0);
        for(int i=0;i<(int)tri_a.size();i++){used[tri_a[i]]=1;used[tri_b[i]]=1;used[tri_c[i]]=1;}
        vector<int> remap(vx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(vx[i]);nvy.push_back(vy[i]);nvz.push_back(vz[i]);}
        vector<int> na,nb,nc;
        for(int i=0;i<(int)tri_a.size();i++){int a=remap[tri_a[i]],b=remap[tri_b[i]],c=remap[tri_c[i]];
            if(a<0||b<0||c<0||a==b||b==c||a==c)continue;na.push_back(a);nb.push_back(b);nc.push_back(c);}
        vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);tri_a.swap(na);tri_b.swap(nb);tri_c.swap(nc);}
    // Face dedup
    {vector<uint64_t> keys;keys.reserve(tri_a.size());
        for(int i=0;i<(int)tri_a.size();i++){int mn=min({tri_a[i],tri_b[i],tri_c[i]}),mx=max({tri_a[i],tri_b[i],tri_c[i]}),md=tri_a[i]+tri_b[i]+tri_c[i]-mn-mx;
            keys.push_back(((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx);}
        vector<int> ord(keys.size());for(int i=0;i<(int)ord.size();i++)ord[i]=i;
        sort(ord.begin(),ord.end(),[&](int a,int b){return keys[a]<keys[b];});
        vector<int> na,nb,nc;
        for(int i=0;i<(int)ord.size();i++){int idx=ord[i];
            if(i==0||keys[ord[i-1]]!=keys[idx]){na.push_back(tri_a[idx]);nb.push_back(tri_b[idx]);nc.push_back(tri_c[idx]);}}
        tri_a.swap(na);tri_b.swap(nb);tri_c.swap(nc);}
}

int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);
    if(nv<=4){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    // Grid resolution: fine enough to minimize non-manifold, coarse enough for compression
    int r=max(12,min(180,(int)ceil(sqrt((double)nv/5.0))));

    vector<float> ovx,ovy,ovz;vector<int> ofa,ofb,ofc;

    // Step 1: Vertex clustering
    vertexClustering(sx,sy,sz,fi,fj,fk,nv,nf,r,ovx,ovy,ovz,ofa,ofb,ofc);

    if(ofa.size()<4){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    // Step 2: Initial cleanup
    fastCleanup(ovx,ovy,ovz,ofa,ofb,ofc);

    // Step 3: Split non-manifold vertices (UF-based, safer than BFS)
    splitNonManifold_v2(ovx,ovy,ovz,ofa,ofb,ofc);

    // Step 4: Normal repair
    repairNormalsCentroid(ovx,ovy,ovz,ofa,ofb,ofc);

    // Step 5: Final cleanup
    fastCleanup(ovx,ovy,ovz,ofa,ofb,ofc);

    if(ofa.empty()){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

    string out;out.reserve(ovx.size()*40+ofa.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofa.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){
        nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofa.size();i++){
        nn=snprintf(l,sizeof l,"f %d %d %d\n",ofa[i]+1,ofb[i]+1,ofc[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
