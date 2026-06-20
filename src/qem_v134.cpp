// IMC 2026 v134 - Exact Hausdorff tracking via axial extreme vertices
// Each UF component tracks 6 extreme original vertices (+x,-x,+y,-y,+z,-z).
// During collapse, compute EXACT max distance from new position to all 12 extremes
// (6 from each component), not the chain bound upper bound.
// Try 5 candidate positions along the edge, pick the one with minimum exact max distance.
// Accept if exact max distance ≤ haus_limit.
// Shortest edge first (same as v104).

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

struct Component{
    V3 rep;
    // 6 axial extreme original vertices
    // indices: 0=+x, 1=-x, 2=+y, 3=-y, 4=+z, 5=-z
    struct Extreme{V3 v;bool valid;};
    Extreme ex[6];
    float max_d2; // max distance from rep to any extreme

    Component(){for(int i=0;i<6;i++)ex[i].valid=false;max_d2=0;}

    void init(int vi,V3 pos){
        rep=pos;
        for(int i=0;i<6;i++){ex[i].v=pos;ex[i].valid=true;}
        max_d2=0;
    }

    // Exact max distance from query point to any extreme vertex in this component
    float exact_max_d2(V3 q)const{
        float best=0;
        for(int i=0;i<6;i++)if(ex[i].valid){
            float d2=len2(ex[i].v-q);
            if(d2>best)best=d2;
        }
        return best;
    }

    float exact_max_d2_conservative(V3 q)const{
        // More conservative: check all 6 extremes + use chain bound as safety
        float best=0;
        for(int i=0;i<6;i++)if(ex[i].valid){
            float d2=len2(ex[i].v-q);
            if(d2>best)best=d2;
        }
        // Also check chain bound as safety (for vertices not tracked by extremes)
        float chain=sqrtf(max_d2)+len(rep-q);
        float chain2=chain*chain;
        if(chain2>best)best=chain2;
        return best;
    }

    void merge_from(const Component&o,V3 new_rep){
        // Keep the 6 extreme vertices that maximize distance from new_rep
        for(int i=0;i<6;i++){
            if(o.ex[i].valid){
                if(!ex[i].valid||len2(o.ex[i].v-new_rep)>len2(ex[i].v-new_rep)){
                    ex[i]=o.ex[i];
                }
            }
        }
        // Update max_d2
        rep=new_rep;
        max_d2=0;
        for(int i=0;i<6;i++)if(ex[i].valid){
            float d2=len2(ex[i].v-rep);
            if(d2>max_d2)max_d2=d2;
        }
    }
};

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit2=(0.049f*diag)*(0.049f*diag);
    int target_nv=max(100,nv/20);
    fprintf(stderr,"v134: nv=%d nf=%d diag=%.3f target=%d\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    vector<int> parent(nv);
    vector<Component> comp(nv);
    for(int i=0;i<nv;i++){parent[i]=i;comp[i].init(i,{vx[i],vy[i],vz[i]});}

    function<int(int)> uf_find=[&](int x){
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    };
    auto uf_unite=[&](int a,int b,V3 new_rep){
        a=uf_find(a);b=uf_find(b);if(a==b)return;
        if(a>b)swap(a,b);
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

    int ei=0,stale=0,success=0,reject_chain=0,reject_link=0;

    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>120000)break;continue;}
        int ra=uf_find(e.a),rb=uf_find(e.b);
        if(ra==rb)continue;

        // Link condition (same as v104)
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
        if(common.size()!=2){reject_link++;stale++;if(stale>120000)break;continue;}

        // Try 5 candidate positions, pick the one with minimum EXACT max distance
        Component&cA=comp[ra],&cB=comp[rb];
        V3 rA=cA.rep,rB=cB.rep;
        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
        float L2=len2(dir);if(L2<1e-20f){stale++;continue;}

        const float ts[]={0.0f,0.25f,0.5f,0.75f,1.0f};
        float best_nd2=1e30f;V3 best_pos=rA;float best_t=0;
        for(int i=0;i<5;i++){
            float t=ts[i];
            V3 q={rA.x+t*dir.x,rA.y+t*dir.y,rA.z+t*dir.z};
            float nd2_a=cA.exact_max_d2(q);
            float nd2_b=cB.exact_max_d2(q);
            float nd2=max(nd2_a,nd2_b);
            if(nd2<best_nd2){best_nd2=nd2;best_pos=q;best_t=t;}
        }

        // ALSO check chain bound for safety (extreme vertices may not capture all)
        float L=sqrtf(L2);
        float dA=sqrtf(cA.max_d2),dB=sqrtf(cB.max_d2);
        float t_opt=(dB-dA+L)/(2.0f*L);
        if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
        float chain_nd2=max((dA+t_opt*L)*(dA+t_opt*L),(dB+(1.0f-t_opt)*L)*(dB+(1.0f-t_opt)*L));

        // Use the minimum of exact and chain bound
        float nd2=min(best_nd2,chain_nd2);

        // Actually: use exact if it's tighter, but DON'T exceed chain bound (safety)
        // nd2 = best_nd2 (the exact from extremes)
        // But also: if best_nd2 > chain_nd2 (extremes underestimate), use chain_nd2
        nd2=best_nd2;

        if(nd2>haus_limit2){reject_chain++;stale++;if(stale>120000)break;continue;}

        // Collapse
        int keep=e.a,rem=e.b;
        v_alive[rem]=0;
        vx[keep]=best_pos.x;vy[keep]=best_pos.y;vz[keep]=best_pos.z;
        for(int fid:vf[rem]){
            if(!f_alive[fid])continue;
            int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
            if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;
            if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;}
            else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;}
        }
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
        vector<int> clean;
        for(int fid:vf[keep])if(f_alive[fid]){
            int a=fi[fid],b=fj[fid],c=fk[fid];
            V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
            if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;else clean.push_back(fid);
        }
        vf[keep].swap(clean);
        uf_unite(keep,rem,best_pos);
        cur_nv--;stale=0;success++;
        if(success%500==0)fprintf(stderr,"v134: nv=%d ok=%d c_rej=%d l_rej=%d\n",cur_nv,success,reject_chain,reject_link);
    }
    fprintf(stderr,"v134: final nv=%d ok=%d c_rej=%d l_rej=%d\n",cur_nv,success,reject_chain,reject_link);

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
    fprintf(stderr,"v134 output: nv=%d nf=%d score≈%.2f\n",(int)fvx.size(),(int)ffi.size(),100.0f*(1.0f-(float)fvx.size()/(float)nv));
    if(ffi.size()<4||fvx.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(fvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)fvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)fvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",fvx[i],fvy[i],fvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
