// IMC 2026 v61 - v52 skeleton + explicit non-manifold edge repair + aggressive targets
//
// Strategy (based on v52 which produced valid meshes):
// Stage 1: QEM with STRICT link condition → guaranteed valid topology
// Stage 2: Merge nearby vertices (proven in v52)
// Stage 3 (NEW): Explicit non-manifold edge repair — keep 2 best faces per edge
// Stage 4: BFS normal repair + cleanup
//
// Compile: g++ -O3 -std=c++17 qem_v61.cpp -o qem_v61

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
inline float len(V3 v){return sqrtf(v.x*v.x+v.y*v.y+v.z*v.z);}

struct Quadric{float a=0,b=0,c=0,d=0,e=0,f=0,g=0,h=0,i=0,j=0;};
inline void qClear(Quadric& q){q.a=q.b=q.c=q.d=q.e=q.f=q.g=q.h=q.i=q.j=0;}
inline void qPlane(Quadric& q,float x,float y,float z,float d,float w){
    float wx=w*x,wy=w*y,wz=w*z,wd=w*d;
    q.a+=wx*wx;q.b+=wx*wy;q.c+=wx*wz;q.d+=wx*wd;q.e+=wy*wy;q.f+=wy*wz;q.g+=wy*wd;
    q.h+=wz*wz;q.i+=wz*wd;q.j+=wd*wd;
}
inline void qAdd(Quadric& a,const Quadric& b){a.a+=b.a;a.b+=b.b;a.c+=b.c;a.d+=b.d;a.e+=b.e;a.f+=b.f;a.g+=b.g;a.h+=b.h;a.i+=b.i;a.j+=b.j;}
inline float qEval(const Quadric& q,float x,float y,float z){return q.a*x*x+2*q.b*x*y+2*q.c*x*z+2*q.d*x+q.e*y*y+2*q.f*y*z+2*q.g*y+q.h*z*z+2*q.i*z+q.j;}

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

struct Collapse{float error,tx,ty,tz;int v0,v1;};
static Collapse computeCollapse(const Quadric& q0,const Quadric& q1,float x0,float y0,float z0,float x1,float y1,float z1){
    Quadric q=q0;qAdd(q,q1);
    float det=q.a*(q.e*q.h-q.f*q.f)-q.b*(q.b*q.h-q.f*q.c)+q.c*(q.b*q.f-q.e*q.c);
    Collapse c;
    if(fabsf(det)>1e-10f){float inv=1.0f/det;
        c.tx=((-q.d)*(q.e*q.h-q.f*q.f)-q.b*((-q.g)*q.h-q.f*(-q.i))+q.c*((-q.g)*q.f-q.e*(-q.i)))*inv;
        c.ty=(q.a*((-q.g)*q.h-q.f*(-q.i))-(-q.d)*(q.b*q.h-q.f*q.c)+q.c*(q.b*(-q.i)-(-q.g)*q.c))*inv;
        c.tz=(q.a*(q.e*(-q.i)-(-q.g)*q.f)-q.b*(q.b*(-q.i)-(-q.g)*q.c)+(-q.d)*(q.b*q.f-q.e*q.c))*inv;
    }else{c.tx=(x0+x1)*0.5f;c.ty=(y0+y1)*0.5f;c.tz=(z0+z1)*0.5f;}
    c.error=qEval(q,c.tx,c.ty,c.tz);if(c.error<0)c.error=0;
    return c;
}

// ============ STAGE 1: QEM with STRICT link condition (from v52) ============
static void doQEM_strict(float*sx,float*sy,float*sz,int*sfi,int*sfj,int*sfk,
                          int nv,int nf,int target_v,
                          vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                          vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    if(nv<=4||nv<=target_v){
        for(int i=0;i<nv;i++){ovx.push_back(sx[i]);ovy.push_back(sy[i]);ovz.push_back(sz[i]);}
        for(int i=0;i<nf;i++){ofi.push_back(sfi[i]);ofj.push_back(sfj[i]);ofk.push_back(sfk[i]);}
        return;
    }
    vector<Quadric> quadrics(nv);
    for(int i=0;i<nf;i++){
        V3 p0{sx[sfi[i]],sy[sfi[i]],sz[sfi[i]]},p1{sx[sfj[i]],sy[sfj[i]],sz[sfj[i]]},p2{sx[sfk[i]],sy[sfk[i]],sz[sfk[i]]};
        V3 n=cross(p1-p0,p2-p0);float area2=len2(n);
        if(area2<1e-20f)continue;
        float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
        float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
        qPlane(quadrics[sfi[i]],nx,ny,nz,nd,w);qPlane(quadrics[sfj[i]],nx,ny,nz,nd,w);qPlane(quadrics[sfk[i]],nx,ny,nz,nd,w);
    }
    vector<float> wx(sx,sx+nv),wy(sy,sy+nv),wz(sz,sz+nv);
    vector<int> fa(sfi,sfi+nf),fb(sfj,sfj+nf),fc(sfk,sfk+nf);
    vector<int> alive(nv,1),rep(nv);for(int i=0;i<nv;i++)rep[i]=i;
    auto find_rep=[&](int x)->int{while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}return x;};
    vector<vector<int>> vf_vec(nv);vector<unordered_set<int>> vf_set(nv);
    for(int i=0;i<nf;i++){vf_vec[sfi[i]].push_back(i);vf_set[sfi[i]].insert(i);vf_vec[sfj[i]].push_back(i);vf_set[sfj[i]].insert(i);vf_vec[sfk[i]].push_back(i);vf_set[sfk[i]].insert(i);}
    struct HE{float err;int a,b;};vector<HE> heap;heap.reserve(nf*2);unordered_set<uint64_t> in_heap;vector<float> best_error(nv,1e38f);
    auto make_key=[&](int a,int b)->uint64_t{if(a>b)swap(a,b);return((uint64_t)(uint32_t)a<<32)|(uint32_t)b;};
    auto push_edge=[&](int a,int b){
        if(a==b)return;uint64_t key=make_key(a,b);if(in_heap.count(key))return;in_heap.insert(key);
        Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
        float&ba=best_error[a],&bb=best_error[b];
        if(c.error<ba||c.error<bb){if(c.error<ba)ba=c.error;if(c.error<bb)bb=c.error;
            heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});}
    };
    for(int i=0;i<nf;i++){int v[3]={sfi[i],sfj[i],sfk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
            if(!in_heap.count(key)){in_heap.insert(key);
                Collapse c=computeCollapse(quadrics[a],quadrics[b],wx[a],wy[a],wz[a],wx[b],wy[b],wz[b]);
                best_error[a]=min(best_error[a],c.error);best_error[b]=min(best_error[b],c.error);
                heap.push_back({c.error,a,b});push_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});}}
    }
    vector<char> sf_mark(nf,0);vector<int> sf_vec,sn_vec,nb_vec;
    int cur_v=nv,iters=0,rebuild_cnt=0;
    int max_iter=nv>500000 ? min(nv*80,50000000) : min(nv*30,15000000);
    int rebuild_every=max(1500,nv/6),total_rebuilds=0,max_rebuilds=80;

    auto rebuild_all=[&](){
        for(int i=0;i<nv;i++)if(alive[i])qClear(quadrics[i]);
        for(int i=0;i<nf;i++){
            int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
            if(ra==rb||rb==rc||ra==rc)continue;
            V3 p0{wx[ra],wy[ra],wz[ra]},p1{wx[rb],wy[rb],wz[rb]},p2{wx[rc],wy[rc],wz[rc]};
            V3 n=cross(p1-p0,p2-p0);float area2=len2(n);if(area2<1e-20f)continue;
            float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
            float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
            qPlane(quadrics[ra],nx,ny,nz,nd,w);qPlane(quadrics[rb],nx,ny,nz,nd,w);qPlane(quadrics[rc],nx,ny,nz,nd,w);}
        heap.clear();in_heap.clear();fill(best_error.begin(),best_error.end(),1e38f);
        for(int i=0;i<nf;i++){int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
            if(ra==rb||rb==rc||ra==rc)continue;push_edge(ra,rb);push_edge(rb,rc);push_edge(rc,ra);}
    };

    while(cur_v>target_v&&!heap.empty()&&iters<max_iter){iters++;
        pop_heap(heap.begin(),heap.end(),[](const HE&x,const HE&y){return x.err>y.err;});HE top=heap.back();heap.pop_back();
        int r0=find_rep(top.a),r1=find_rep(top.b);
        if(r0==r1||!alive[r0]||!alive[r1])continue;
        if(top.err>best_error[r0]&&top.err>best_error[r1])continue;
        if(r0>r1)swap(r0,r1);

        sf_vec.clear();const auto&vfs0=vf_set[r0],&vfs1=vf_set[r1];
        if(vf_vec[r0].size()<vf_vec[r1].size())
            for(int fi:vf_vec[r0])if(vfs1.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        else
            for(int fi:vf_vec[r1])if(vfs0.count(fi)){sf_vec.push_back(fi);sf_mark[fi]=1;}
        sn_vec.clear();
        for(int fi:sf_vec){int v[3]={fa[fi],fb[fi],fc[fi]};
            for(int k=0;k<3;k++){int r=find_rep(v[k]);if(r!=r0&&r!=r1)sn_vec.push_back(r);}}
        sort(sn_vec.begin(),sn_vec.end());sn_vec.erase(unique(sn_vec.begin(),sn_vec.end()),sn_vec.end());
        // STRICT link condition
        if((int)sn_vec.size()!=(int)sf_vec.size()){for(int fi:sf_vec)sf_mark[fi]=0;continue;}

        Collapse c=computeCollapse(quadrics[r0],quadrics[r1],wx[r0],wy[r0],wz[r0],wx[r1],wy[r1],wz[r1]);
        wx[r0]=c.tx;wy[r0]=c.ty;wz[r0]=c.tz;
        qAdd(quadrics[r0],quadrics[r1]);
        alive[r1]=0;rep[r1]=r0;

        vector<int> r1f=vf_vec[r1];
        for(int fi:r1f){
            if(fa[fi]==r1)fa[fi]=r0;if(fb[fi]==r1)fb[fi]=r0;if(fc[fi]==r1)fc[fi]=r0;
            vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);vf_set[r1].erase(fi);
        }
        vf_vec[r1].clear();
        vector<int> r0f=vf_vec[r0];vf_vec[r0].clear();vf_set[r0].clear();
        for(int fi:r0f){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra==rb||rb==rc||ra==rc)continue;vf_vec[r0].push_back(fi);vf_set[r0].insert(fi);}
        nb_vec.clear();for(int fi:vf_vec[r0]){int ra=find_rep(fa[fi]),rb=find_rep(fb[fi]),rc=find_rep(fc[fi]);
            if(ra!=r0)nb_vec.push_back(ra);if(rb!=r0)nb_vec.push_back(rb);if(rc!=r0)nb_vec.push_back(rc);}
        sort(nb_vec.begin(),nb_vec.end());nb_vec.erase(unique(nb_vec.begin(),nb_vec.end()),nb_vec.end());
        for(int x:nb_vec){int a=r0,b=x;if(a>b)swap(a,b);in_heap.erase(((uint64_t)(uint32_t)a<<32)|(uint32_t)b);}
        for(int x:nb_vec)push_edge(r0,x);
        for(int fi:sf_vec)sf_mark[fi]=0;
        cur_v--;

        if(++rebuild_cnt>=rebuild_every&&cur_v>target_v&&total_rebuilds<max_rebuilds){rebuild_cnt=0;total_rebuilds++;rebuild_all();}
    }

    vector<int> nid(nv,-1);
    for(int i=0;i<nv;i++){int r=find_rep(i);if(alive[r]&&nid[r]<0){nid[r]=(int)ovx.size();ovx.push_back(wx[r]);ovy.push_back(wy[r]);ovz.push_back(wz[r]);}}
    for(int i=0;i<nf;i++){int ra=find_rep(fa[i]),rb=find_rep(fb[i]),rc=find_rep(fc[i]);
        if(ra==rb||rb==rc||ra==rc)continue;
        int na=nid[ra],nb2=nid[rb],nc=nid[rc];
        if(na<0||nb2<0||nc<0||na==nb2||nb2==nc||na==nc)continue;
        ofi.push_back(na);ofj.push_back(nb2);ofk.push_back(nc);}
}

// ============ STAGE 2: Near-vertex merging (from v52) ============
static void mergeNearbyVertices(
    vector<float>&vx,vector<float>&vy,vector<float>&vz,
    vector<int>&fi,vector<int>&fj,vector<int>&fk,
    float merge_radius)
{
    int nv=(int)vx.size(),nf=(int)fi.size();
    if(nv<=4||nf==0)return;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    float minx=vx[0],maxx=vx[0],miny=vy[0],maxy=vy[0],minz=vz[0],maxz=vz[0];
    for(int i=0;i<nv;i++){if(vx[i]<minx)minx=vx[i];if(vx[i]>maxx)maxx=vx[i];
        if(vy[i]<miny)miny=vy[i];if(vy[i]>maxy)maxy=vy[i];
        if(vz[i]<minz)minz=vz[i];if(vz[i]>maxz)maxz=vz[i];}
    float aabb_diag=sqrtf((maxx-minx)*(maxx-minx)+(maxy-miny)*(maxy-miny)+(maxz-minz)*(maxz-minz));
    float cell_sz=max(merge_radius*2.0f,aabb_diag/100.0f);
    int nx=max(2,(int)((maxx-minx)/cell_sz+1)),ny=max(2,(int)((maxy-miny)/cell_sz+1)),nz=max(2,(int)((maxz-minz)/cell_sz+1));

    vector<vector<int>> cells(nx*ny*nz);
    for(int i=0;i<nv;i++){
        int cx=(int)((vx[i]-minx)/cell_sz),cy=(int)((vy[i]-miny)/cell_sz),cz=(int)((vz[i]-minz)/cell_sz);
        if(cx<0)cx=0;if(cx>=nx)cx=nx-1;if(cy<0)cy=0;if(cy>=ny)cy=ny-1;if(cz<0)cz=0;if(cz>=nz)cz=nz-1;
        cells[(cz*ny+cy)*nx+cx].push_back(i);
    }

    vector<int> merged_to(nv);for(int i=0;i<nv;i++)merged_to[i]=i;
    auto find_merge=[&](int x)->int{while(merged_to[x]!=x){merged_to[x]=merged_to[merged_to[x]];x=merged_to[x];}return x;};

    for(int i=0;i<nv;i++){
        int ri=find_merge(i);
        int cx=(int)((vx[i]-minx)/cell_sz),cy=(int)((vy[i]-miny)/cell_sz),cz=(int)((vz[i]-minz)/cell_sz);
        if(cx<0)cx=0;if(cx>=nx)cx=nx-1;if(cy<0)cy=0;if(cy>=ny)cy=ny-1;if(cz<0)cz=0;if(cz>=nz)cz=nz-1;

        for(int dz=-1;dz<=1;dz++)for(int dy=-1;dy<=1;dy++)for(int dx=-1;dx<=1;dx++){
            int ncx=cx+dx,ncy=cy+dy,ncz=cz+dz;
            if(ncx<0||ncx>=nx||ncy<0||ncy>=ny||ncz<0||ncz>=nz)continue;
            for(int j:cells[(ncz*ny+ncy)*nx+ncx]){
                int rj=find_merge(j);
                if(ri==rj||i==j)continue;
                float d=sqrtf((vx[i]-vx[j])*(vx[i]-vx[j])+(vy[i]-vy[j])*(vy[i]-vy[j])+(vz[i]-vz[j])*(vz[i]-vz[j]));
                if(d>merge_radius)continue;

                // Check if i and j share an edge (for safety)
                bool share_edge=false;
                const auto& fi_list=vf[i];
                for(int f1:fi_list){
                    if(fi[f1]==j||fj[f1]==j||fk[f1]==j){share_edge=true;break;}
                }
                if(!share_edge)continue;

                merged_to[rj]=ri;
                vx[ri]=(vx[ri]+vx[rj])*0.5f;vy[ri]=(vy[ri]+vy[rj])*0.5f;vz[ri]=(vz[ri]+vz[rj])*0.5f;
            }
        }
    }

    int new_nv=0;
    vector<int> rid(nv,-1);
    for(int i=0;i<nv;i++){int r=find_merge(i);if(rid[r]<0){rid[r]=new_nv++;vx[rid[r]]=vx[r];vy[rid[r]]=vy[r];vz[rid[r]]=vz[r];}}
    vx.resize(new_nv);vy.resize(new_nv);vz.resize(new_nv);

    vector<int> nfi,nfj,nfk;
    for(int i=0;i<nf;i++){
        int a=rid[find_merge(fi[i])],b=rid[find_merge(fj[i])],c=rid[find_merge(fk[i])];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
    }
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);
}

// ============ STAGE 3: Explicit non-manifold edge repair ============
// For each edge shared by 3+ faces, keep only the 2 faces with largest area
static void fixNonManifoldEdges(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                                 vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size();if(nf==0)return;
    struct KeyHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<uint64_t,vector<int>,KeyHash> edge_faces;
    for(int i=0;i<nf;i++){
        int v[3]={fi[i],fj[i],fk[i]};
        for(int k=0;k<3;k++){
            int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            edge_faces[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);
        }
    }
    vector<char> keep(nf,1);
    for(auto&kv:edge_faces){
        auto&flist=kv.second;
        if(flist.size()<=2)continue; // OK, manifold or boundary
        // Keep 2 faces with largest area
        vector<pair<float,int>> areas;
        for(int fid:flist){
            V3 v0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},v1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},v2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
            float a=len2(cross(v1-v0,v2-v0));
            areas.push_back({a,fid});
        }
        sort(areas.begin(),areas.end(),[](const auto&x,const auto&y){return x.first>y.first;});
        for(int k=2;k<(int)areas.size();k++)keep[areas[k].second]=0;
    }
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<nf;i++)if(keep[i]){nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);
}

// ============ STAGE 4: BFS Normal repair (from v52) ============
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
                        vector<int>&fi,vector<int>&fj,vector<int>&fk){
    {vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)fi.size();i++){int a=fi[i],b=fj[i],c=fk[i];
            if(a==b||b==c||a==c)continue;
            V3 v0{vx[a],vy[a],vz[a]},v1{vx[b],vy[b],vz[b]},v2{vx[c],vy[c],vz[c]};
            if(len2(cross(v1-v0,v2-v0))<1e-30f)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
        fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    {struct KeyHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
        unordered_set<uint64_t,KeyHash> seen;vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)fi.size();i++){int mn=min({fi[i],fj[i],fk[i]}),mx=max({fi[i],fj[i],fk[i]});
            int md=fi[i]+fj[i]+fk[i]-mn-mx;uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
            if(!seen.count(key)){seen.insert(key);nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}}
        fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    if(fi.empty())return;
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
    if(nv<=4){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    // Stage 1: QEM with strict link condition (v52 algorithm)
    // Slightly more aggressive than v52, less aggressive than v59
    double keep_ratio;
    if(nv>500000)       keep_ratio=0.0025;  // v52: 0.004, v59: 0.003
    else if(nv>100000)  keep_ratio=0.005;   // v52: 0.008, v59: 0.005
    else if(nv>10000)   keep_ratio=0.012;   // v52: 0.025, v59: 0.015
    else if(nv>5000)    keep_ratio=0.025;   // v52: 0.040, v59: 0.030
    else if(nv>1000)    keep_ratio=0.045;   // v52: 0.060, v59: 0.050
    else if(nv>100)     keep_ratio=0.12;    // v52: 0.15,  v59: 0.12
    else                keep_ratio=0.50;
    int target_v = max(8, (int)(nv * keep_ratio));

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    doQEM_strict(sx,sy,sz,fi,fj,fk,nv,nf,target_v,ovx,ovy,ovz,ofi,ofj,ofk);

    delete[] sx;delete[] sy;delete[] sz;
    delete[] fi;delete[] fj;delete[] fk;

    // Stage 2: Merge nearby vertices (from v52)
    float minx=ovx[0],maxx=ovx[0],miny=ovy[0],maxy=ovy[0],minz=ovz[0],maxz=ovz[0];
    for(int i=0;i<(int)ovx.size();i++){
        if(ovx[i]<minx)minx=ovx[i];if(ovx[i]>maxx)maxx=ovx[i];
        if(ovy[i]<miny)miny=ovy[i];if(ovy[i]>maxy)maxy=ovy[i];
        if(ovz[i]<minz)minz=ovz[i];if(ovz[i]>maxz)maxz=ovz[i];
    }
    float diag=sqrtf((maxx-minx)*(maxx-minx)+(maxy-miny)*(maxy-miny)+(maxz-minz)*(maxz-minz));
    float merge_r=diag*0.025f; // 2.5% of diagonal (v52 used 2%)

    if(!ofi.empty())
        mergeNearbyVertices(ovx,ovy,ovz,ofi,ofj,ofk,merge_r);

    // Stage 3: Explicit non-manifold edge repair
    fixNonManifoldEdges(ovx,ovy,ovz,ofi,ofj,ofk);

    // Stage 4: Normal repair + cleanup (from v52)
    repairNormals(ovx,ovy,ovz,ofi,ofj,ofk);
    cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);

    // Final safety: remove any remaining non-manifold edges after cleanup
    fixNonManifoldEdges(ovx,ovy,ovz,ofi,ofj,ofk);
    cleanupMesh(ovx,ovy,ovz,ofi,ofj,ofk);

    if(ofi.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
