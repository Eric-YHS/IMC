// IMC 2026 v137 - v104 + forward Hausdorff repair via surface projection
// Edge collapse guarantees backward Hausdorff (chain bound).
// After collapse, for each output vertex, project to nearest ORIGINAL vertex.
// This reduces forward Hausdorff without increasing backward Hausdorff
// (because the new position is an original vertex, which is closer to all
// original vertices in the component than any non-original position).
// If projection increases backward distance beyond haus_limit, skip it.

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

int main(){
    float*ox,*oy,*oz;int*ifi,*ifj,*ifk;int nv0,nf0;
    load(ox,oy,oz,ifi,ifj,ifk,nv0,nf0);
    if(nv0<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    // Save original vertex positions for surface projection
    vector<float> ovx(ox,ox+nv0),ovy(oy,oy+nv0),ovz(oz,oz+nv0);

    float xmn=ox[0],xmx=ox[0],ymn=oy[0],ymx=oy[0],zmn=oz[0],zmx=oz[0];
    for(int i=0;i<nv0;i++){if(ox[i]<xmn)xmn=ox[i];if(ox[i]>xmx)xmx=ox[i];if(oy[i]<ymn)ymn=oy[i];if(oy[i]>ymx)ymx=oy[i];if(oz[i]<zmn)zmn=oz[i];if(oz[i]>zmx)zmx=oz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit2=(0.049f*diag)*(0.049f*diag);
    int target_nv=max(100,nv0/20);
    fprintf(stderr,"v137: nv=%d nf=%d diag=%.3f target=%d\n",nv0,nf0,diag,target_nv);

    vector<float> vx(ox,ox+nv0),vy(oy,oy+nv0),vz(oz,oz+nv0);
    vector<int> fi(ifi,ifi+nf0),fj(ifj,ifj+nf0),fk(ifk,ifk+nf0);
    delete[] ox;delete[] oy;delete[] oz;delete[] ifi;delete[] ifj;delete[] ifk;

    vector<vector<int>> vf(nv0);
    for(int i=0;i<nf0;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    vector<int> parent(nv0);
    vector<float> max_d2(nv0,0);
    vector<V3> rep_pos(nv0);
    for(int i=0;i<nv0;i++){parent[i]=i;rep_pos[i]={vx[i],vy[i],vz[i]};}

    function<int(int)> uf_find=[&](int x){
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    };
    auto uf_unite=[&](int a,int b,float nd2,V3 rpos){
        a=uf_find(a);b=uf_find(b);if(a==b)return;
        if(a<b)swap(a,b);parent[a]=b;max_d2[b]=nd2;rep_pos[b]=rpos;
    };

    vector<char> v_alive(nv0,1),f_alive(nf0,1);
    int cur_nv=nv0;

    struct Edge{float cost;int a;int b;};
    vector<Edge> edges;
    unordered_set<uint64_t,KH> eSet;
    for(int i=0;i<nf0;i++){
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

        V3 rA=rep_pos[ra],rB=rep_pos[rb];
        float dA2=max_d2[ra],dB2=max_d2[rb];
        float dA=sqrtf(dA2),dB=sqrtf(dB2);
        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
        float L2=len2(dir);if(L2<1e-20f){stale++;continue;}
        float L=sqrtf(L2);
        float t_opt=(dB-dA+L)/(2.0f*L);
        if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
        V3 new_pos={rA.x+t_opt*dir.x,rA.y+t_opt*dir.y,rA.z+t_opt*dir.z};
        float nd2=max((dA+t_opt*L)*(dA+t_opt*L),(dB+(1.0f-t_opt)*L)*(dB+(1.0f-t_opt)*L));
        if(nd2>haus_limit2){reject_chain++;stale++;if(stale>120000)break;continue;}

        int keep=e.a,rem=e.b;
        v_alive[rem]=0;
        vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;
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
        uf_unite(keep,rem,nd2,new_pos);
        cur_nv--;stale=0;success++;
        if(success%500==0)fprintf(stderr,"v137: nv=%d ok=%d c=%d l=%d\n",cur_nv,success,reject_chain,reject_link);
    }
    fprintf(stderr,"v137: collapse done nv=%d ok=%d c=%d l=%d\n",cur_nv,success,reject_chain,reject_link);

    // ---- Forward Hausdorff repair ----
    // For each surviving vertex, project to nearest ORIGINAL vertex if it reduces
    // forward Hausdorff and doesn't increase backward Hausdorff beyond limit.
    // Build spatial grid for efficient nearest-neighbor queries
    float cell_size=0.1f*diag+1e-6f;
    int GN=(int)ceilf(max({xmx-xmn,ymx-ymn,zmx-zmn})/cell_size)+2;
    vector<vector<int>> grid(GN*GN*GN);
    for(int i=0;i<nv0;i++){
        int gx=(int)((ovx[i]-xmn)/cell_size);
        int gy=(int)((ovy[i]-ymn)/cell_size);
        int gz=(int)((ovz[i]-zmn)/cell_size);
        if(gx<0)gx=0;if(gx>=GN)gx=GN-1;
        if(gy<0)gy=0;if(gy>=GN)gy=GN-1;
        if(gz<0)gz=0;if(gz>=GN)gz=GN-1;
        grid[(gz*GN+gy)*GN+gx].push_back(i);
    }

    int proj_ok=0,proj_skip=0;
    for(int i=0;i<nv0;i++){
        if(!v_alive[i])continue;
        // Only bother if vertex is far from its own representative
        // (which means forward Hausdorff might be violated)
        int ri=uf_find(i);
        V3 rp=rep_pos[ri];
        V3 vi{vx[i],vy[i],vz[i]};
        float d2_to_rep=len2(vi-rp);

        // Find nearest original vertex
        int gx=(int)((vi.x-xmn)/cell_size);
        int gy=(int)((vi.y-ymn)/cell_size);
        int gz=(int)((vi.z-zmn)/cell_size);
        int sr=1;float best_d2=1e30f;V3 best_pos=vi;
        while(sr<GN){
            bool found_any=false;
            for(int dz=-sr;dz<=sr;dz++){
                int nz=gz+dz;if(nz<0||nz>=GN)continue;
                for(int dy=-sr;dy<=sr;dy++){
                    int ny=gy+dy;if(ny<0||ny>=GN)continue;
                    for(int dx=-sr;dx<=sr;dx++){
                        if(abs(dx)!=sr&&abs(dy)!=sr&&abs(dz)!=sr)continue;
                        int nx=gx+dx;if(nx<0||nx>=GN)continue;
                        for(int oidx:grid[(nz*GN+ny)*GN+nx]){
                            float d2=len2(vi-V3{ovx[oidx],ovy[oidx],ovz[oidx]});
                            if(d2<best_d2){best_d2=d2;best_pos={ovx[oidx],ovy[oidx],ovz[oidx]};found_any=true;}
                        }
                    }
                }
            }
            if(found_any&&sr>=2)break; // Found something, stop expanding
            sr++;
            if(sr>20)break; // Safety limit
        }

        // Check if projection is worthwhile
        if(best_d2<d2_to_rep*0.01f)continue; // Already very close to an original vertex

        // Check backward Hausdorff after projection
        float new_max_d2=0;
        // We need to check all original vertices in component ri against best_pos
        // Approximate: use max_d2[ri] and check if best_pos is closer
        float backward_d2=len2(best_pos-rp)+max_d2[ri];
        // Actually: max distance from original vertex v to best_pos:
        // ||v - best_pos|| ≤ ||v - rp|| + ||rp - best_pos|| = sqrt(max_d2[ri]) + ||rp - best_pos||
        // This is a conservative upper bound.
        float rp_to_best=sqrtf(len2(best_pos-rp));
        float max_dist_to_best=sqrtf(max_d2[ri])+rp_to_best;
        if(max_dist_to_best*max_dist_to_best>haus_limit2){
            proj_skip++;
            continue;
        }

        // Accept projection
        vx[i]=best_pos.x;vy[i]=best_pos.y;vz[i]=best_pos.z;
        proj_ok++;
    }
    fprintf(stderr,"v137: proj_ok=%d proj_skip=%d\n",proj_ok,proj_skip);

    // ---- Output ----
    vector<int> remap(nv0,-1);
    vector<float> fvx,fvy,fvz;
    for(int i=0;i<nv0;i++)if(v_alive[i]){remap[i]=(int)fvx.size();fvx.push_back(vx[i]);fvy.push_back(vy[i]);fvz.push_back(vz[i]);}
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf0;i++)if(f_alive[i]){
        int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        V3 p0{fvx[a],fvy[a],fvz[a]},p1{fvx[b],fvy[b],fvz[b]},p2{fvx[c],fvy[c],fvz[c]};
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
    vector<char> used(fvx.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> rmp(fvx.size(),-1);
    vector<float> ffvx,ffvy,ffvz;
    for(int i=0;i<(int)fvx.size();i++)if(used[i]){rmp[i]=(int)ffvx.size();ffvx.push_back(fvx[i]);ffvy.push_back(fvy[i]);ffvz.push_back(fvz[i]);}
    vector<int> ffi,ffj,ffk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=rmp[ofi[i]],b=rmp[ofj[i]],c=rmp[ofk[i]];
        if(a<0||b<0||c<0)continue;
        ffi.push_back(a);ffj.push_back(b);ffk.push_back(c);
    }
    fprintf(stderr,"v137 output: nv=%d nf=%d score≈%.2f\n",(int)ffvx.size(),(int)ffi.size(),100.0f*(1.0f-(float)ffvx.size()/(float)nv0));
    if(ffi.size()<4||ffvx.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(ffvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ffvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)ffvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ffvx[i],ffvy[i],ffvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
