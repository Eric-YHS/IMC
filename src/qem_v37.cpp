// IMC 2026 v37 - Vertex Clustering + Non-Manifold Splitting
//
// Strategy:
// 1. Vertex clustering on grid → high compression, O(n) time/memory
// 2. Split non-manifold vertices (detect + separate disconnected face groups)
// 3. Centroid normal repair + cleanup
//
// Compile: g++ -O3 -std=c++17 qem_v37.cpp -o qem_v37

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

// Vertex clustering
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

// Split non-manifold vertices
static void splitNonManifold(
    vector<float>&vx,vector<float>&vy,vector<float>&vz,
    vector<int>&tri_a,vector<int>&tri_b,vector<int>&tri_c)
{
    int nv=(int)vx.size(),nf=(int)tri_a.size();

    // Build vertex→face lists
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[tri_a[i]].push_back(i);vf[tri_b[i]].push_back(i);vf[tri_c[i]].push_back(i);}

    vector<int> face_comp(nf,-1);
    vector<int> comp_faces;

    for(int vid=0;vid<nv;vid++){
        auto& flist=vf[vid];
        if((int)flist.size()<=1)continue;

        // Build edge sharing between faces at this vertex
        unordered_map<int,int> edge_to_face;
        int ncomps=0;

        for(int f_idx:flist){
            if(face_comp[f_idx]>=0)continue;

            // BFS from this face
            comp_faces.clear();
            face_comp[f_idx]=ncomps;
            comp_faces.push_back(f_idx);
            int qh=0;

            while(qh<(int)comp_faces.size()){
                int cf=comp_faces[qh++];
                // Get the two vertices of cf that are not vid
                int vv[3]={tri_a[cf],tri_b[cf],tri_c[cf]};
                int ov[2],oc=0;
                for(int k=0;k<3;k++)if(vv[k]!=vid)ov[oc++]=vv[k];

                for(int k=0;k<2;k++){
                    auto it=edge_to_face.find(ov[k]);
                    if(it!=edge_to_face.end()){
                        int nbr=it->second;
                        if(face_comp[nbr]<0){face_comp[nbr]=ncomps;comp_faces.push_back(nbr);}
                        edge_to_face.erase(it);
                    }else{edge_to_face[ov[k]]=cf;}
                }
            }
            edge_to_face.clear();
            ncomps++;
        }

        if(ncomps<=1){for(int f:flist)face_comp[f]=-1;continue;}

        // Split: keep component 0 at vid, create copies for components 1..ncomps-1
        vector<int> comp_vid(ncomps);
        comp_vid[0]=vid;
        for(int c=1;c<ncomps;c++){
            comp_vid[c]=(int)vx.size();
            vx.push_back(vx[vid]);vy.push_back(vy[vid]);vz.push_back(vz[vid]);
            vf.push_back({});
        }

        for(int f:flist){
            int c=face_comp[f];
            if(c>0){
                int new_v=comp_vid[c];
                if(tri_a[f]==vid)tri_a[f]=new_v;
                if(tri_b[f]==vid)tri_b[f]=new_v;
                if(tri_c[f]==vid)tri_c[f]=new_v;
            }
            face_comp[f]=-1; // reset for next vertex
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

    // Grid resolution: r = cbrt(nv * K) where K controls compression
    // K=0.5→tight, K=2.0→loose
    int r=max(8,min(150,(int)ceil(cbrt((double)nv*0.8))));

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

    // Step 3: Split non-manifold vertices
    splitNonManifold(ovx,ovy,ovz,ofa,ofb,ofc);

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
