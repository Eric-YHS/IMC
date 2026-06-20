// IMC 2026 v152 - Vertex Removal (Decimation) + Hole Re-triangulation
// COMPLETELY bypasses link condition by using vertex removal instead of edge collapse.
// Strategy:
// 1. For each vertex, compute QEM cost (distance to original face planes)
// 2. Sort vertices by ascending QEM cost (flattest regions first)
// 3. For each vertex:
//    a. Get ordered one-ring neighbors
//    b. Remove vertex and its incident faces
//    c. Triangulate the hole with fan triangulation
//    d. Check Hausdorff: distance from vertex to each new face plane ≤ limit
//    e. If invalid, restore vertex and faces
// 4. No edge collapse → no link condition bottleneck!

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <algorithm>
#include <cmath>
using namespace std;

struct V3{float x,y,z;};
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V3 operator+(V3 a,V3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
inline V3 operator*(V3 a,float f){return {a.x*f,a.y*f,a.z*f};}
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}
inline float len(V3 v){return sqrtf(v.x*v.x+v.y*v.y+v.z*v.z);}

struct KH{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};

static vector<char> buf;
static void load(float*&vx,float*&vy,float*&vz,int*&fi,int*&fj,int*&fk,int&nv,int&nf){
    buf.clear();buf.reserve(1<<27);char tmp[1<<16];size_t n;
    while((n=fread(tmp,1,sizeof(tmp),stdin))>0)buf.insert(buf.end(),tmp,tmp+n);
    buf.push_back(0);char*p=buf.data();
    nv=(int)strtol(p,&p,10);nf=(int)strtol(p,&p,10);
    vx=new float[nv];vy=new float[nv];vz=new float[nv];
    fi=new int[nf];fj=new int[nf];fk=new int[nf];
    for(int i=0;i<nv;++i){while(*p&&*p<=' ')++p;++p;vx[i]=strtof(p,&p);vy[i]=strtof(p,&p);vz[i]=strtof(p,&p);}
    for(int i=0;i<nf;++i){while(*p&&*p<=' ')++p;++p;fi[i]=(int)strtol(p,&p,10)-1;fj[i]=(int)strtol(p,&p,10)-1;fk[i]=(int)strtol(p,&p,10)-1;}
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit2=(0.049f*diag)*(0.049f*diag);
    int target_nv=max(100,nv/20);
    fprintf(stderr,"v152: nv=%d nf=%d diag=%.3f target=%d (vertex removal)\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    vector<float> orig_x(vx),orig_y(vy),orig_z(vz);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // Vertex-to-face adjacency
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;

    // Compute QEM cost for each vertex: sum of squared distances to face planes
    vector<float> qem_cost(nv,0);
    for(int i=0;i<nv;i++){
        float cost=0;
        for(int fid:vf[i]){
            V3 p0{orig_x[fi[fid]],orig_y[fi[fid]],orig_z[fi[fid]]},
               p1{orig_x[fj[fid]],orig_y[fj[fid]],orig_z[fj[fid]]},
               p2{orig_x[fk[fid]],orig_y[fk[fid]],orig_z[fk[fid]]};
            V3 n=cross(p1-p0,p2-p0);
            float area2=len2(n);
            if(area2<1e-30f)continue;
            float il=1.0f/sqrtf(area2);
            V3 normal={n.x*il,n.y*il,n.z*il};
            float d=-dot(normal,p0);
            float dist=dot(normal,{orig_x[i],orig_y[i],orig_z[i]})+d;
            cost+=dist*dist;
        }
        qem_cost[i]=cost;
    }

    // Sort vertices by ascending QEM cost
    vector<int> vert_order(nv);
    for(int i=0;i<nv;i++)vert_order[i]=i;
    sort(vert_order.begin(),vert_order.end(),[&](int a,int b){return qem_cost[a]<qem_cost[b];});

    int success=0,haus_rej=0,topo_rej=0;

    for(int vi=0;vi<nv && cur_nv>target_nv;vi++){
        int v=vert_order[vi];
        if(!v_alive[v])continue;

        // Get alive one-ring neighbors in order
        // Collect all neighbor vertices from alive faces
        vector<pair<int,int>> ring_edges; // (neighbor, face_id)
        for(int fid:vf[v]){
            if(!f_alive[fid])continue;
            int n1,n2;
            if(fi[fid]==v){n1=fj[fid];n2=fk[fid];}
            else if(fj[fid]==v){n1=fi[fid];n2=fk[fid];}
            else{n1=fi[fid];n2=fj[fid];}
            ring_edges.push_back({n1,fid});
            ring_edges.push_back({n2,fid});
        }

        // Build ordered one-ring: follow edges around v
        // For each face, the two non-v vertices are adjacent in the one-ring
        vector<int> one_ring;
        {
            unordered_set<int> visited;
            // Start from first face
            if(ring_edges.empty()){topo_rej++;continue;}
            int first_fid=-1;
            for(int fid:vf[v])if(f_alive[fid]){first_fid=fid;break;}
            if(first_fid<0)continue;

            int curr,prev;
            if(fi[first_fid]==v){curr=fj[first_fid];prev=fk[first_fid];}
            else if(fj[first_fid]==v){curr=fk[first_fid];prev=fi[first_fid];}
            else{curr=fi[first_fid];prev=fj[first_fid];}
            one_ring.push_back(curr);
            visited.insert(first_fid);

            // Follow the ring
            int start=curr;
            bool closed=false;
            for(int iter=0;iter<50;iter++){
                // Find the other face sharing edge (v, curr)
                int next_fid=-1,next_v=-1;
                for(int fid:vf[v]){
                    if(!f_alive[fid]||visited.count(fid))continue;
                    int a=fi[fid],b=fj[fid],c=fk[fid];
                    if((a==v&&b==curr)||(b==v&&a==curr)||(a==v&&c==curr)||(c==v&&a==curr)||(b==v&&c==curr)||(c==v&&b==curr)){
                        next_fid=fid;
                        if(a==v&&b==curr)next_v=c;
                        else if(b==v&&a==curr)next_v=c;
                        else if(a==v&&c==curr)next_v=b;
                        else if(c==v&&a==curr)next_v=b;
                        else if(b==v&&c==curr)next_v=a;
                        else next_v=a;
                        break;
                    }
                }
                if(next_fid<0||next_v<0)break;
                if(next_v==start){closed=true;break;}
                one_ring.push_back(next_v);
                visited.insert(next_fid);
                curr=next_v;
            }
            if(!closed || one_ring.size()<3){topo_rej++;continue;}
        }

        // Fan triangulation: create faces (one_ring[0], one_ring[i], one_ring[i+1])
        // Check Hausdorff: distance from v to each new face's plane
        int k=(int)one_ring.size();
        bool valid=true;
        V3 vpos{orig_x[v],orig_y[v],orig_z[v]};
        for(int i=1;i<k-1;i++){
            V3 p0{vx[one_ring[0]],vy[one_ring[0]],vz[one_ring[0]]},
               p1{vx[one_ring[i]],vy[one_ring[i]],vz[one_ring[i]]},
               p2{vx[one_ring[i+1]],vy[one_ring[i+1]],vz[one_ring[i+1]]};
            V3 n=cross(p1-p0,p2-p0);
            float area2=len2(n);
            if(area2<1e-25f){valid=false;break;}
            float il=1.0f/sqrtf(area2);
            float d=-dot({n.x*il,n.y*il,n.z*il},p0);
            float dist=fabsf(dot({n.x*il,n.y*il,n.z*il},vpos)+d);
            if(dist*dist>haus_limit2){valid=false;break;}
        }
        if(!valid){haus_rej++;continue;}

        // REMOVE vertex v: delete all its incident faces, add new fan faces
        for(int fid:vf[v])f_alive[fid]=0;
        vf[v].clear();
        v_alive[v]=0;

        // Add new faces
        for(int i=1;i<k-1;i++){
            int a=one_ring[0],b=one_ring[i],c=one_ring[i+1];
            if(!v_alive[a]||!v_alive[b]||!v_alive[c])continue;
            int new_fid=(int)fi.size();
            fi.push_back(a);fj.push_back(b);fk.push_back(c);
            f_alive.push_back(1);
            vf[a].push_back(new_fid);
            vf[b].push_back(new_fid);
            vf[c].push_back(new_fid);
        }

        cur_nv--;success++;
        if(success%500==0)fprintf(stderr,"v152: nv=%d ok=%d h=%d t=%d\n",cur_nv,success,haus_rej,topo_rej);
    }

    fprintf(stderr,"v152 FINAL: nv=%d/%d ok=%d h=%d t=%d\n",cur_nv,nv,success,haus_rej,topo_rej);
    // Update nf to match the expanded vectors
    nf=(int)fi.size();

    // Output
    vector<int> remap(nv,-1);
    vector<float> ovx,ovy,ovz;
    for(int i=0;i<nv;i++)if(v_alive[i]){remap[i]=(int)ovx.size();ovx.push_back(vx[i]);ovy.push_back(vy[i]);ovz.push_back(vz[i]);}
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++)if(f_alive[i]){
        int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        V3 p0{ovx[a],ovy[a],ovz[a]},p1{ovx[b],ovy[b],ovz[b]},p2{ovx[c],ovy[c],ovz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
    unordered_set<uint64_t,KH> seen;
    vector<int> dfi,dfj,dfk;
    for(int i=0;i<(int)ofi.size();i++){
        int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]});
        int md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
        if(!seen.count(((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx))
            {seen.insert(((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx);dfi.push_back(ofi[i]);dfj.push_back(ofj[i]);dfk.push_back(ofk[i]);}
    }
    ofi.swap(dfi);ofj.swap(dfj);ofk.swap(dfk);
    vector<char> used(ovx.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> rmp(ovx.size(),-1);
    vector<float> fvx,fvy,fvz;
    for(int i=0;i<(int)ovx.size();i++)if(used[i]){rmp[i]=(int)fvx.size();fvx.push_back(ovx[i]);fvy.push_back(ovy[i]);fvz.push_back(ovz[i]);}
    vector<int> ffi,ffj,ffk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=rmp[ofi[i]],b=rmp[ofj[i]],c=rmp[ofk[i]];
        if(a<0||b<0||c<0)continue;
        ffi.push_back(a);ffj.push_back(b);ffk.push_back(c);
    }
    fprintf(stderr,"v152 output: nv=%d nf=%d\n",(int)fvx.size(),(int)ffi.size());
    if(ffi.size()<4||fvx.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(fvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)fvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)fvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",fvx[i],fvy[i],fvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
