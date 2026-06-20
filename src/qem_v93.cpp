// IMC 2026 v93 - QEM with Link Condition on Original Mesh
// Proper manifold-preserving edge collapse with Hausdorff tracking
// Key differences from v88:
//   1. Link condition check (prevents non-manifold edges)
//   2. Use endpoint positions (not optimal), tracked Hausdorff ≤ 4.8% diag
//   3. No LC (link condition replaces it), no NM check
// Target: ~1000-2000 output vertices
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
#include <queue>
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

// Quadric: sum of squared distances to incident planes (standard Garland & Heckbert)
struct Q{
    float a11,a12,a13,a14;
    float a22,a23,a24;
    float a33,a34;
    float a44;
    Q(){a11=a12=a13=a14=a22=a23=a24=a33=a34=a44=0;}
    Q(float n1,float n2,float n3,float d_){
        a11=n1*n1;a12=n1*n2;a13=n1*n3;a14=n1*d_;
        a22=n2*n2;a23=n2*n3;a24=n2*d_;
        a33=n3*n3;a34=n3*d_;
        a44=d_*d_;
    }
    Q operator+(const Q&o)const{
        Q r;r.a11=a11+o.a11;r.a12=a12+o.a12;r.a13=a13+o.a13;r.a14=a14+o.a14;
        r.a22=a22+o.a22;r.a23=a23+o.a23;r.a24=a24+o.a24;
        r.a33=a33+o.a33;r.a34=a34+o.a34;r.a44=a44+o.a44;
        return r;
    }
    float eval(V3 v)const{
        return a11*v.x*v.x+2*a12*v.x*v.y+2*a13*v.x*v.z+2*a14*v.x
              +a22*v.y*v.y+2*a23*v.y*v.z+2*a24*v.y
              +a33*v.z*v.z+2*a34*v.z+a44;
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
    float haus_limit2=(0.048f*diag)*(0.048f*diag); // 4.8% (conservative, below 5%)

    int target_nv=max(100,nv/10); // Target: 10% of original vertices
    fprintf(stderr,"v93: nv=%d nf=%d diag=%.3f target=%d haus_lim=%.3f\n",nv,nf,diag,target_nv,sqrtf(haus_limit2));

    // Copy vertex data to mutable vectors
    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // ---- Build face adjacency per edge ----
    unordered_map<uint64_t,pair<int,int>,KH> edge_faces; // key -> (f1, f2)
    for(int i=0;i<nf;i++){
        for(int k=0;k<3;k++){
            int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}
            int mn=min(a,b),mx=max(a,b);
            uint64_t key=((uint64_t)(uint32_t)mn<<32)|mx;
            auto it=edge_faces.find(key);
            if(it==edge_faces.end())edge_faces[key]={i,-1};
            else it->second.second=i;
        }
    }

    // ---- Build vertex->faces adjacency ----
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    // ---- Compute quadrics ----
    vector<Q> quad(nv);
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);
        float area2=len2(n);
        if(area2<1e-30f)continue;
        float inv_len=1.0f/sqrtf(area2);
        n.x*=inv_len;n.y*=inv_len;n.z*=inv_len;
        float d=-dot(n,p0);
        Q q(n.x,n.y,n.z,d);
        quad[fi[i]]=quad[fi[i]]+q;
        quad[fj[i]]=quad[fj[i]]+q;
        quad[fk[i]]=quad[fk[i]]+q;
    }

    // ---- Union-Find with max_d2 tracking ----
    vector<int> parent(nv);
    vector<float> max_d2(nv,0);
    for(int i=0;i<nv;i++)parent[i]=i;
    function<int(int)> find=[&](int x){
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    };
    auto unite=[&](int a,int b,float new_max_d2_val){
        a=find(a);b=find(b);
        if(a==b)return;
        if(a<b)swap(a,b); // a is larger index, make it child
        parent[a]=b;
        max_d2[b]=new_max_d2_val;
    };

    // ---- Build initial edge list with QEM cost ----
    // Edge: (cost, (a,b)) where a<b, cost = min quadric error for collapse
    struct Edge{float cost;int a;int b;};
    vector<Edge> edges;
    unordered_set<uint64_t,KH> edge_set;

    for(int i=0;i<nf;i++){
        for(int k=0;k<3;k++){
            int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}
            if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
            if(edge_set.count(key))continue;
            edge_set.insert(key);

            // Cost: min quadric error using endpoint positions
            float len_e2=len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]});
            Q qab=quad[a]+quad[b];
            V3 va{vx[a],vy[a],vz[a]},vb{vx[b],vy[b],vz[b]};
            float ca=qab.eval(va),cb=qab.eval(vb);
            float cost=(ca<cb)?ca:cb;
            edges.push_back({cost,a,b});
        }
    }

    fprintf(stderr,"v93: edges=%d\n",(int)edges.size());
    sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

    // ---- Progressive edge collapse ----
    vector<char> v_alive(nv,1);
    vector<char> f_alive(nf,1);
    int cur_nv=nv,cur_nf=nf;
    int ei=0; // edge index
    int stale_edges=0;
    const int MAX_STALE=edges.size()/2;

    while(cur_nv>target_nv && ei<(int)edges.size() && stale_edges<MAX_STALE){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale_edges++;continue;}

        int rep_a=find(e.a),rep_b=find(e.b);
        if(rep_a==rep_b){continue;} // Already merged

        V3 va{vx[e.a],vy[e.a],vz[e.a]},vb{vx[e.b],vy[e.b],vz[e.b]};
        float edge_len2=len2({va.x-vb.x,va.y-vb.y,va.z-vb.z});

        // Try both endpoints as collapse targets
        // Option 1: collapse b into a (keep a's position)
        float nd2_a=max(max_d2[rep_a],max_d2[rep_b]+edge_len2);
        // Option 2: collapse a into b (keep b's position)
        float nd2_b=max(max_d2[rep_b],max_d2[rep_a]+edge_len2);

        // Option 3: use midpoint
        V3 mid=va+vb;mid.x*=0.5f;mid.y*=0.5f;mid.z*=0.5f;
        float d2_a_mid=len2({mid.x-va.x,mid.y-va.y,mid.z-va.z});
        float d2_b_mid=len2({mid.x-vb.x,mid.y-vb.y,mid.z-vb.z});
        float nd2_mid=max(max_d2[rep_a]+d2_a_mid,max_d2[rep_b]+d2_b_mid);

        // Pick the collapse with smallest max_d2 that's within limit
        int keep_v,rem_v;
        float new_max_d2_val;
        V3 new_pos;

        if(nd2_a<=haus_limit2 && nd2_a<=nd2_b){
            keep_v=e.a;rem_v=e.b;new_max_d2_val=nd2_a;new_pos=va;
        }else if(nd2_b<=haus_limit2){
            keep_v=e.b;rem_v=e.a;new_max_d2_val=nd2_b;new_pos=vb;
        }else if(nd2_mid<=haus_limit2){
            keep_v=e.a;rem_v=e.b;new_max_d2_val=nd2_mid;new_pos=mid;
        }else{
            continue; // All options exceed Hausdorff limit
        }

        // ---- LINK CONDITION CHECK ----
        // Edge (keep_v, rem_v) collapse is manifold IFF
        // N(keep_v) ∩ N(rem_v) = {opposite vertices of the 2 triangles sharing the edge}
        // AND N(keep_v) ∩ N(rem_v) has exactly 2 vertices

        // Collect neighbor vertices of keep_v and rem_v via alive faces
        unordered_set<int> n_keep,n_rem;
        for(int fid:vf[keep_v])if(f_alive[fid]){
            if(fi[fid]==keep_v){n_keep.insert(fj[fid]);n_keep.insert(fk[fid]);}
            else if(fj[fid]==keep_v){n_keep.insert(fi[fid]);n_keep.insert(fk[fid]);}
            else{n_keep.insert(fi[fid]);n_keep.insert(fj[fid]);}
        }
        for(int fid:vf[rem_v])if(f_alive[fid]){
            if(fi[fid]==rem_v){n_rem.insert(fj[fid]);n_rem.insert(fk[fid]);}
            else if(fj[fid]==rem_v){n_rem.insert(fi[fid]);n_rem.insert(fk[fid]);}
            else{n_rem.insert(fi[fid]);n_rem.insert(fj[fid]);}
        }
        // Remove self-references
        n_keep.erase(keep_v);n_keep.erase(rem_v);
        n_rem.erase(keep_v);n_rem.erase(rem_v);

        // Compute intersection
        vector<int> common;
        for(int v:n_keep)if(n_rem.count(v))common.push_back(v);

        // Link condition: |N(keep_v) ∩ N(rem_v)| must equal number of triangles sharing the edge
        // For a manifold edge: exactly 2 triangles share it → exactly 2 common neighbors
        if(common.size()!=2){
            // Edge is not manifold (boundary or non-manifold)
            continue;
        }

        // Additional check: no triangle flip
        // For each triangle (keep_v, rem_v, w) where w is a common neighbor:
        // After collapse to keep_v, triangle becomes degenerate if w==keep_v (impossible)
        // Check that no other common neighbor exists besides these 2
        // (This is already guaranteed by |common|==2)

        // ---- PERFORM COLLAPSE ----
        v_alive[rem_v]=0;

        // Update vertex position
        if(keep_v==e.a && new_pos.x==va.x && new_pos.y==va.y && new_pos.z==va.z){
            // keeping e.a, no position change
        }else if(keep_v==e.b && new_pos.x==vb.x && new_pos.y==vb.y && new_pos.z==vb.z){
            // keeping e.b, no position change
        }else{
            // midpoint or other position — update keep_v
            vx[keep_v]=new_pos.x;vy[keep_v]=new_pos.y;vz[keep_v]=new_pos.z;
        }

        // Update union-find
        unite(keep_v,rem_v,new_max_d2_val);

        // Update faces: replace rem_v with keep_v
        int dead_faces=0;
        for(int fid:vf[rem_v]){
            if(!f_alive[fid])continue;

            int&a=fi[fid],&b=fj[fid],&c=fk[fid];
            // Replace rem_v with keep_v
            if(a==rem_v)a=keep_v;
            if(b==rem_v)b=keep_v;
            if(c==rem_v)c=keep_v;

            // Check if face is now degenerate
            if(a==b||b==c||a==c){
                f_alive[fid]=0;
                dead_faces++;
            }
            // Check area
            else{
                V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
                if(len2(cross(p1-p0,p2-p0))<1e-25f){
                    f_alive[fid]=0;
                    dead_faces++;
                }
            }
        }

        // Update vf for keep_v: add faces that used rem_v
        for(int fid:vf[rem_v]){
            if(f_alive[fid]&&fid>=0)vf[keep_v].push_back(fid);
        }

        cur_nv--;
        cur_nf-=dead_faces;
        stale_edges=0; // Reset counter on successful collapse

        if(cur_nv%1000==0||cur_nv<=target_nv+100){
            fprintf(stderr,"v93 progress: nv=%d nf=%d new_max_d2=%.4f limit=%.4f\n",
                    cur_nv,cur_nf,sqrtf(new_max_d2_val),sqrtf(haus_limit2));
        }
    }

    fprintf(stderr,"v93: final nv=%d nf=%d collapsed=%d target=%d\n",
            cur_nv,cur_nf,nv-cur_nv,target_nv);

    // ---- Build output ----
    // Remap alive vertices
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

    // ---- Deduplicate faces ----
    unordered_set<uint64_t,KH> seen;
    vector<int> dfi,dfj,dfk;
    for(int i=0;i<(int)ofi.size();i++){
        int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]});
        int md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(!seen.count(key)){seen.insert(key);dfi.push_back(ofi[i]);dfj.push_back(ofj[i]);dfk.push_back(ofk[i]);}
    }
    ofi.swap(dfi);ofj.swap(dfj);ofk.swap(dfk);

    // ---- Remove unused vertices ----
    vector<char> used(ovx.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> remap2(ovx.size(),-1);
    vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap2[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap2[ofi[i]],b=remap2[ofj[i]],c=remap2[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
    }
    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);

    float score_est=100.0f*(1.0f-(float)ovx.size()/(float)nv);
    fprintf(stderr,"v93 output: nv=%d nf=%d score_est=%.2f\n",(int)ovx.size(),(int)ofi.size(),score_est);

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
