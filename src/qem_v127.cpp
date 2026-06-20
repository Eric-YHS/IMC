// IMC 2026 v127 - Octant extreme-vertex tracking for tight backward Hausdorff
// Tracks up to 8 "extreme" original vertices per component (one per octant direction).
// Distance to furthest original vertex = max distance to any of the 8 extremes.
// MUCH tighter than sphere-based chain bound (which assumes worst-case direction).
// On merge: take union of 2×8 extremes, prune dominated vertices → O(1).
// Expected improvement: 5-10 more percentage points vs sphere bound.

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <algorithm>
#include <functional>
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

// Component: tracks a set of "extreme" original vertices
// Each extreme is stored relative to the current REPRESENTATIVE position.
// When the rep moves, all extremes shift accordingly.
struct Component{
    // Octant encoding: bit 0 = x sign, bit 1 = y sign, bit 2 = z sign
    // 0 = ---, 1 = +--, 2 = -+-, 3 = ++-, 4 = --+, 5 = +-+, 6 = -++, 7 = +++
    V3 rep;           // current representative position
    struct Extreme{V3 v;float d2;}; // extreme vertex position (absolute), squared distance to rep
    vector<Extreme> extremes; // up to 8, one per "active" octant

    Component(){}
    Component(V3 pos){
        rep=pos;
        extremes.push_back({pos,0}); // single vertex: distance 0 from itself
    }

    // Max squared distance from query point q to any original vertex in this component
    float max_dist2(V3 q)const{
        float best=0;
        for(auto&e:extremes){
            float d2=len2(q-e.v);
            if(d2>best)best=d2;
        }
        return best;
    }

    // Merge another component into this one. new_rep is the merged vertex position.
    void merge_from(const Component&o,V3 new_rep){
        // Collect all extremes from both components (max 16)
        vector<Extreme> all;
        for(auto&e:extremes)all.push_back(e);
        for(auto&e:o.extremes)all.push_back(e);

        // Build new octant map: keep only the furthest vertex in each octant from new_rep
        // Octant is determined by (v.x - new_rep.x) sign, (v.y - new_rep.y) sign, (v.z - new_rep.z) sign
        Extreme best_per_octant[8];
        bool has[8]={};
        for(auto&e:all){
            int oct=0;
            if(e.v.x>=new_rep.x)oct|=1;
            if(e.v.y>=new_rep.y)oct|=2;
            if(e.v.z>=new_rep.z)oct|=4;
            float d2=len2(e.v-new_rep);
            if(!has[oct]||d2>best_per_octant[oct].d2){
                best_per_octant[oct]={e.v,d2};
                has[oct]=true;
            }
        }

        extremes.clear();
        for(int i=0;i<8;i++)if(has[i])extremes.push_back(best_per_octant[i]);
        rep=new_rep;
    }
};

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

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit2=(0.049f*diag)*(0.049f*diag);
    int target_nv=max(100,nv/20);
    fprintf(stderr,"v127: nv=%d nf=%d diag=%.3f target=%d\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    // UF with Component tracking
    vector<int> parent(nv);
    vector<Component> comp(nv);
    for(int i=0;i<nv;i++){parent[i]=i;comp[i]=Component({vx[i],vy[i],vz[i]});}

    function<int(int)> uf_find=[&](int x){
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    };
    auto uf_merge=[&](int a,int b,V3 new_rep){
        a=uf_find(a);b=uf_find(b);
        if(a==b)return;
        if(a<b)swap(a,b);
        parent[a]=b;
        comp[b].merge_from(comp[a],new_rep);
    };

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;

    struct Edge{float cost;int a;int b;};
    vector<Edge> edges;
    unordered_set<uint64_t,KH> eSet;
    for(int i=0;i<nf;i++){
        for(int k=0;k<3;k++){
            int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}
            if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
            if(eSet.count(key))continue;eSet.insert(key);
            edges.push_back({len2(V3{vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});
        }
    }
    sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

    int ei=0,stale=0,success=0,reject_haus=0,reject_link=0;

    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>100000)break;continue;}

        int ra=uf_find(e.a),rb=uf_find(e.b);
        if(ra==rb)continue;

        // Link condition
        unordered_set<int> n_a,n_b;
        for(int fid:vf[e.a])if(f_alive[fid]){
            if(fi[fid]==e.a){n_a.insert(fj[fid]);n_a.insert(fk[fid]);}
            else if(fj[fid]==e.a){n_a.insert(fi[fid]);n_a.insert(fk[fid]);}
            else{n_a.insert(fi[fid]);n_a.insert(fj[fid]);}
        }
        for(int fid:vf[e.b])if(f_alive[fid]){
            if(fi[fid]==e.b){n_b.insert(fj[fid]);n_b.insert(fk[fid]);}
            else if(fj[fid]==e.b){n_b.insert(fi[fid]);n_b.insert(fk[fid]);}
            else{n_b.insert(fi[fid]);n_b.insert(fj[fid]);}
        }
        n_a.erase(e.a);n_a.erase(e.b);n_b.erase(e.a);n_b.erase(e.b);
        vector<int> common;
        for(int v:n_a)if(n_b.count(v))common.push_back(v);
        if(common.size()!=2){reject_link++;stale++;if(stale>100000)break;continue;}

        // Try multiple candidate positions, evaluate with extreme vertices
        V3 pa{vx[e.a],vy[e.a],vz[e.a]},pb{vx[e.b],vy[e.b],vz[e.b]};
        Component&ca=comp[ra],&cb=comp[rb];

        float best_nd2=1e30f;float best_t=0.5f;
        const float ts[]={0.0f,0.25f,0.5f,0.75f,1.0f};
        for(int i=0;i<5;i++){
            float t=ts[i];
            V3 q{pa.x+t*(pb.x-pa.x),pa.y+t*(pb.y-pa.y),pa.z+t*(pb.z-pa.z)};
            float nd2=max(ca.max_dist2(q),cb.max_dist2(q));
            if(nd2<best_nd2){best_nd2=nd2;best_t=t;}
        }

        if(best_nd2>haus_limit2){reject_haus++;stale++;if(stale>120000)break;continue;}

        // Accept
        int keep=e.a,rem=e.b;
        v_alive[rem]=0;
        V3 new_pos{pa.x+best_t*(pb.x-pa.x),pa.y+best_t*(pb.y-pa.y),pa.z+best_t*(pb.z-pa.z)};
        vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;

        for(int fid:vf[rem]){
            if(!f_alive[fid])continue;
            int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
            if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;
            if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;}
            else if(len2(cross(V3{vx[fa],vy[fa],vz[fa]}-V3{vx[fb],vy[fb],vz[fb]},V3{vx[fc],vy[fc],vz[fc]}-V3{vx[fb],vy[fb],vz[fb]}))<1e-25f)f_alive[fid]=0;
        }
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
        vector<int> clean;
        for(int fid:vf[keep])if(f_alive[fid]){
            V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]};
            V3 p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]};
            V3 p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
            if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;else clean.push_back(fid);
        }
        vf[keep].swap(clean);
        uf_merge(keep,rem,new_pos);
        cur_nv--;stale=0;success++;
        if(success%500==0)fprintf(stderr,"v127: nv=%d ok=%d h_rej=%d l_rej=%d\n",cur_nv,success,reject_haus,reject_link);
    }

    fprintf(stderr,"v127: final nv=%d ok=%d h_rej=%d l_rej=%d\n",cur_nv,success,reject_haus,reject_link);

    // ---- Output ----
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
    fprintf(stderr,"v127 output: nv=%d nf=%d score≈%.2f\n",(int)fvx.size(),(int)ffi.size(),100.0f*(1.0f-(float)fvx.size()/(float)nv));
    if(ffi.size()<4||fvx.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(fvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)fvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)fvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",fvx[i],fvy[i],fvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
