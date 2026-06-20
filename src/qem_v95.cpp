// IMC 2026 v95 - QEM + Link Condition, Iterative Collapse
// v93 (endpoint positions): 36.17 — breakthrough, proves link condition works
// v94 (optimal positions): FAILED — optimal pos created degenerate faces in keep_v's existing face set
// v95: Use BETTER endpoint position (not optimal), iterate until convergence
// Improvements over v93:
//   1. Iterative: make multiple passes, recomputing edges after each pass
//   2. Dynamic target: stop when no more edges can collapse
//   3. Smarter Hausdorff: per-vertex max distance tracked accurately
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

struct Q{
    float a11,a12,a13,a14,a22,a23,a24,a33,a34,a44;
    Q(){a11=a12=a13=a14=a22=a23=a24=a33=a34=a44=0;}
    Q(float nx,float ny,float nz,float d_){
        a11=nx*nx;a12=nx*ny;a13=nx*nz;a14=nx*d_;
        a22=ny*ny;a23=ny*nz;a24=ny*d_;
        a33=nz*nz;a34=nz*d_;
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
    float haus_limit2=(0.048f*diag)*(0.048f*diag);

    // Target: 20% of original vertices (score ~80 if all cases pass)
    int target_nv=max(100,nv/5);
    fprintf(stderr,"v95: nv=%d nf=%d diag=%.3f target=%d\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // Build vertex->faces adjacency
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    // Union-Find with max_d2 tracking
    vector<int> parent(nv);
    vector<float> max_d2(nv,0);
    for(int i=0;i<nv;i++)parent[i]=i;
    function<int(int)> uf_find=[&](int x){
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    };
    auto uf_unite=[&](int a,int b,float nd2){
        a=uf_find(a);b=uf_find(b);
        if(a==b)return;
        if(a<b)swap(a,b);
        parent[a]=b;
        max_d2[b]=nd2;
    };

    vector<char> v_alive(nv,1);
    vector<char> f_alive(nf,1);
    int cur_nv=nv;

    // ---- Iterative passes ----
    for(int pass=0;pass<5;pass++){
        // Recompute quadrics from current faces
        vector<Q> quad(nv);
        for(int i=0;i<nf;i++)if(f_alive[i]){
            V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
            V3 n=cross(p1-p0,p2-p0);
            float area2=len2(n);
            if(area2<1e-30f)continue;
            float il=1.0f/sqrtf(area2);
            Q q(n.x*il,n.y*il,n.z*il,-dot({n.x*il,n.y*il,n.z*il},p0));
            int a=fi[i],b=fj[i],c=fk[i];
            quad[a]=quad[a]+q;
            quad[b]=quad[b]+q;
            quad[c]=quad[c]+q;
        }

        // Compute edge costs (use better endpoint)
        unordered_map<uint64_t,float,KH> edge_cost;
        unordered_set<uint64_t,KH> edge_set;
        for(int i=0;i<nf;i++)if(f_alive[i]){
            for(int k=0;k<3;k++){
                int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}
                if(!v_alive[a]||!v_alive[b])continue;
                if(a>b)swap(a,b);
                uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
                if(edge_set.count(key))continue;
                edge_set.insert(key);

                Q qab=quad[a]+quad[b];
                V3 va{vx[a],vy[a],vz[a]},vb{vx[b],vy[b],vz[b]};
                float ca=qab.eval(va),cb=qab.eval(vb);
                edge_cost[key]=min(ca,cb);
            }
        }

        if(edge_set.empty())break;

        // Sort edges by cost
        vector<pair<float,uint64_t>> sorted;
        for(auto&kv:edge_cost)sorted.push_back({kv.second,kv.first});
        sort(sorted.begin(),sorted.end());

        int pass_collapsed=0;
        int last_haus_skip=0;
        const int MAX_SKIP=10000;

        for(auto&se:sorted){
            if(cur_nv<=target_nv)break;
            if(last_haus_skip>MAX_SKIP)break;

            int a=(int)(se.second>>32),b=(int)(se.second&0xFFFFFFFF);
            if(!v_alive[a]||!v_alive[b])continue;
            if(uf_find(a)==uf_find(b))continue;

            V3 va{vx[a],vy[a],vz[a]},vb{vx[b],vy[b],vz[b]};
            float edge_len2=len2({va.x-vb.x,va.y-vb.y,va.z-vb.z});

            // Pick better endpoint for Hausdorff
            int keep,rem;
            float nd2;
            int ra=uf_find(a),rb=uf_find(b);
            float nd2_a=max(max_d2[ra],max_d2[rb]+edge_len2);
            float nd2_b=max(max_d2[rb],max_d2[ra]+edge_len2);

            if(nd2_a<=haus_limit2 && nd2_a<=nd2_b){
                keep=a;rem=b;nd2=nd2_a;
            }else if(nd2_b<=haus_limit2){
                keep=b;rem=a;nd2=nd2_b;
            }else{
                last_haus_skip++;
                continue;
            }

            // ---- LINK CONDITION ----
            unordered_set<int> n_keep,n_rem;
            for(int fid:vf[keep])if(f_alive[fid]){
                if(fi[fid]==keep){n_keep.insert(fj[fid]);n_keep.insert(fk[fid]);}
                else if(fj[fid]==keep){n_keep.insert(fi[fid]);n_keep.insert(fk[fid]);}
                else{n_keep.insert(fi[fid]);n_keep.insert(fj[fid]);}
            }
            for(int fid:vf[rem])if(f_alive[fid]){
                if(fi[fid]==rem){n_rem.insert(fj[fid]);n_rem.insert(fk[fid]);}
                else if(fj[fid]==rem){n_rem.insert(fi[fid]);n_rem.insert(fk[fid]);}
                else{n_rem.insert(fi[fid]);n_rem.insert(fj[fid]);}
            }
            n_keep.erase(keep);n_keep.erase(rem);
            n_rem.erase(keep);n_rem.erase(rem);

            vector<int> common;
            for(int v:n_keep)if(n_rem.count(v))common.push_back(v);
            if(common.size()!=2)continue;

            // ---- COLLAPSE rem into keep ----
            v_alive[rem]=0;

            // Update faces: replace rem with keep, kill degenerate
            int dead=0;
            for(int fid:vf[rem]){
                if(!f_alive[fid])continue;
                int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
                if(fa==rem)fa=keep;
                if(fb==rem)fb=keep;
                if(fc==rem)fc=keep;
                if(fa==fb||fb==fc||fa==fc){
                    f_alive[fid]=0;dead++;
                }else{
                    V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};
                    if(len2(cross(p1-p0,p2-p0))<1e-25f){
                        f_alive[fid]=0;dead++;
                    }
                }
            }
            for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);

            // Also check vf[keep] for newly degenerate faces (since keep position might change)
            // (keeping endpoint, so position unchanged — no new degeneracies)
            // But faces might have duplicate vertices now
            vector<int> clean_vf;
            for(int fid:vf[keep])if(f_alive[fid])clean_vf.push_back(fid);
            vf[keep].swap(clean_vf);

            uf_unite(keep,rem,nd2);
            cur_nv--;
            pass_collapsed++;
            last_haus_skip=0;
        }

        int cur_nf=0;
        for(int i=0;i<nf;i++)if(f_alive[i])cur_nf++;
        fprintf(stderr,"v95 pass %d: collapsed %d, nv=%d nf=%d\n",
                pass,pass_collapsed,cur_nv,cur_nf);

        if(pass_collapsed==0)break;
    }

    fprintf(stderr,"v95: final nv=%d\n",cur_nv);

    // ---- Build output ----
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

    // Deduplicate
    unordered_set<uint64_t,KH> seen;
    vector<int> dfi,dfj,dfk;
    for(int i=0;i<(int)ofi.size();i++){
        int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]});
        int md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(!seen.count(key)){seen.insert(key);dfi.push_back(ofi[i]);dfj.push_back(ofj[i]);dfk.push_back(ofk[i]);}
    }
    ofi.swap(dfi);ofj.swap(dfj);ofk.swap(dfk);

    // Compact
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
    fprintf(stderr,"v95 output: nv_out=%d nf_out=%d score_est=%.2f\n",
            (int)ovx.size(),(int)ofi.size(),score_est);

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
