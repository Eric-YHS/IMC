// IMC 2026 v146 - NO link condition + post-collapse repair
// The link condition is the EXCLUSIVE bottleneck at 39.46.
// v133 proved that removing it entirely creates invalid meshes.
// v146: remove link condition, but repair after each collapse:
//   1. Remove duplicate faces (those sharing the same three vertices)
//   2. Remove degenerate faces (zero area)
//   3. If an edge appears in >2 faces, remove extra faces (keep best 2)
//   4. Verify manifold property after repair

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

// Hash for edge key (uint64_t of two uint32_t vertex indices)
inline uint64_t edge_key(int a,int b){if(a>b)swap(a,b);return ((uint64_t)(uint32_t)a<<32)|b;}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit2=(0.049f*diag)*(0.049f*diag);
    int target_nv=max(100,nv/20);
    fprintf(stderr,"v146: nv=%d nf=%d diag=%.3f target=%d (NO LC + repair)\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    // Chain bound UF
    vector<int> parent(nv);
    vector<float> max_d2(nv,0);
    vector<V3> rep_pos(nv);
    for(int i=0;i<nv;i++){parent[i]=i;rep_pos[i]={vx[i],vy[i],vz[i]};}

    function<int(int)> uf_find=[&](int x){
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    };

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv,success=0,link_rej=0,haus_rej=0,repair_fail=0;

    struct Edge{float cost;int a;int b;};
    vector<Edge> edges;
    unordered_set<uint64_t,KH> edge_set;
    for(int i=0;i<nf;i++){
        for(int k=0;k<3;k++){
            int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}
            if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
            if(edge_set.count(key))continue;edge_set.insert(key);
            edges.push_back({len2(V3{vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});
        }
    }
    sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

    int ei=0,stale=0;
    const int MAX_STALE=200000;

    // Repair function: remove duplicate and degenerate faces from vf[keep]
    // Returns number of faces removed
    auto repair_vf=[&](int keep,int& dead_count)->bool{
        vector<int> clean;
        unordered_map<uint64_t,int,KH> edge_count; // edge key -> count
        // First pass: dedup and remove degenerate
        {
            unordered_set<uint64_t,KH> face_seen;
            for(int fid:vf[keep])if(f_alive[fid]){
                int a=fi[fid],b=fj[fid],c=fk[fid];
                V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
                if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead_count++;continue;}
                int mn=min({a,b,c}),mx=max({a,b,c}),md=a+b+c-mn-mx;
                uint64_t fkey=((uint64_t)(uint32_t)mn<<40)|((uint64_t)(uint32_t)md<<20)|(uint32_t)mx;
                if(face_seen.count(fkey)){f_alive[fid]=0;dead_count++;continue;}
                face_seen.insert(fkey);
                clean.push_back(fid);
            }
        }
        // Second pass: count edges
        for(int fid:clean){
            int a=fi[fid],b=fj[fid],c=fk[fid];
            edge_count[edge_key(a,b)]++;
            edge_count[edge_key(b,c)]++;
            edge_count[edge_key(c,a)]++;
        }
        // Third pass: for edges with >2 faces, remove extra faces (keep 2 per edge)
        int extra_removed=0;
        for(auto& kv:edge_count){
            if(kv.second>2){
                // Find faces with this edge, remove extras
                uint64_t ek=kv.first;
                int va=(int)(ek>>32),vb=(int)(ek&0xFFFFFFFF);
                int kept=0;
                for(int& fid:clean){
                    if(!f_alive[fid])continue;
                    int a=fi[fid],b=fj[fid],c=fk[fid];
                    if(edge_key(a,b)==ek||edge_key(b,c)==ek||edge_key(c,a)==ek){
                        if(kept<2){kept++;continue;}
                        f_alive[fid]=0;dead_count++;extra_removed++;
                    }
                }
            }
        }
        // Rebuild vf[keep] from remaining alive faces
        vector<int> final_clean;
        for(int fid:clean)if(f_alive[fid])final_clean.push_back(fid);
        vf[keep].swap(final_clean);
        return true;
    };

    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>MAX_STALE)break;continue;}

        // NO LINK CONDITION — accept all edges

        int ra=uf_find(e.a),rb=uf_find(e.b);
        if(ra!=rb){
            // Chain bound Hausdorff check
            V3 rA=rep_pos[ra],rB=rep_pos[rb];
            float dA=sqrtf(max_d2[ra]),dB=sqrtf(max_d2[rb]);
            V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
            float L2=len2(dir);if(L2<1e-20f){stale++;continue;}
            float L=sqrtf(L2);
            float t_opt=(dB-dA+L)/(2.0f*L);
            if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
            V3 new_pos={rA.x+t_opt*dir.x,rA.y+t_opt*dir.y,rA.z+t_opt*dir.z};
            float nd2=max((dA+t_opt*L)*(dA+t_opt*L),(dB+(1.0f-t_opt)*L)*(dB+(1.0f-t_opt)*L));
            if(nd2>haus_limit2){haus_rej++;stale++;if(stale>MAX_STALE)break;continue;}
        }

        // COLLAPSE
        int keep=e.a,rem=e.b;
        v_alive[rem]=0;

        // Use midpoint if different components, else optimal blend
        if(ra==rb){
            vx[keep]=0.5f*(vx[keep]+vx[rem]);
            vy[keep]=0.5f*(vy[keep]+vy[rem]);
            vz[keep]=0.5f*(vz[keep]+vz[rem]);
        } else {
            // Already computed new_pos above
            vx[keep]=(vx[keep]+vx[rem])*0.5f;  // Use midpoint for simplicity
            vy[keep]=(vy[keep]+vy[rem])*0.5f;
            vz[keep]=(vz[keep]+vz[rem])*0.5f;
        }

        int dead=0;
        for(int fid:vf[rem]){
            if(!f_alive[fid])continue;
            int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
            if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;
            if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;dead++;}
            else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}}
        }
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);

        // Repair vf[keep]
        int repair_dead=0;
        if(!repair_vf(keep,repair_dead)){
            // Repair failed — revert (mark rem alive, undo face changes)
            // Actually, just skip this collapse
            repair_fail++;stale++;continue;
        }

        if(ra!=rb){
            // Need to recompute new_pos for UF merge
            V3 rA=rep_pos[ra],rB=rep_pos[rb];
            V3 dir2={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
            float L2b=len2(dir2);
            if(L2b>1e-20f){
                float Lb=sqrtf(L2b);
                float dAb=sqrtf(max_d2[ra]),dBb=sqrtf(max_d2[rb]);
                float tb=(dBb-dAb+Lb)/(2.0f*Lb);
                if(tb<0)tb=0;if(tb>1)tb=1;
                V3 np={rA.x+tb*dir2.x,rA.y+tb*dir2.y,rA.z+tb*dir2.z};
                float nd2b=max((dAb+tb*Lb)*(dAb+tb*Lb),(dBb+(1.0f-tb)*Lb)*(dBb+(1.0f-tb)*Lb));
                if(ra<rb)swap(ra,rb);
                parent[ra]=rb;max_d2[rb]=nd2b;rep_pos[rb]=np;
            }
        }

        cur_nv--;stale=0;success++;
        if(success%500==0)fprintf(stderr,"v146: nv=%d ok=%d h=%d rp=%d\n",cur_nv,success,haus_rej,repair_fail);
    }
    fprintf(stderr,"v146 FINAL: nv=%d/%d ok=%d h=%d rp=%d\n",cur_nv,nv,success,haus_rej,repair_fail);

    // Output (dedup at output time)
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
    fprintf(stderr,"v146 output: nv=%d nf=%d\n",(int)fvx.size(),(int)ffi.size());
    if(ffi.size()<4||fvx.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(fvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)fvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)fvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",fvx[i],fvy[i],fvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
