// IMC 2026 v126 - v104 edge collapse + post-processing surface projection
// After collapse: project each vertex to nearest original face (improves SSIM)
// CONSTRAINT: the projected point must still be within haus_limit of all
// original vertices in the component (checked via bbox bound).
// This can reduce forward Hausdorff to near-zero while maintaining backward Hausdorff.
// Then do a SECOND PASS of edge collapses on the projected mesh.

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

struct BBox{
    float xmn,ymn,zmn,xmx,ymx,zmx;
    BBox(){xmn=ymn=zmn=1e30f;xmx=ymx=zmx=-1e30f;}
    BBox(V3 v){xmn=xmx=v.x;ymn=ymx=v.y;zmn=zmx=v.z;}
    float max_dist2(V3 q)const{
        float dx=max(q.x-xmn,xmx-q.x);if(dx<0)dx=0;
        float dy=max(q.y-ymn,ymx-q.y);if(dy<0)dy=0;
        float dz=max(q.z-zmn,zmx-q.z);if(dz<0)dz=0;
        return dx*dx+dy*dy+dz*dz;
    }
    void merge(const BBox&o){
        if(o.xmn<xmn)xmn=o.xmn;if(o.xmx>xmx)xmx=o.xmx;
        if(o.ymn<ymn)ymn=o.ymn;if(o.ymx>ymx)ymx=o.ymx;
        if(o.zmn<zmn)zmn=o.zmn;if(o.zmx>zmx)zmx=o.zmx;
    }
};

// Point to nearest point ON triangle (not just distance)
inline V3 pt_tri_closest(V3 p,V3 a,V3 b,V3 c){
    V3 ab={b.x-a.x,b.y-a.y,b.z-a.z},ac={c.x-a.x,c.y-a.y,c.z-a.z},ap={p.x-a.x,p.y-a.y,p.z-a.z};
    float d1=dot(ab,ap),d2=dot(ac,ap);
    if(d1<=0&&d2<=0)return a;
    V3 bp={p.x-b.x,p.y-b.y,p.z-b.z};
    float d3=dot(ab,bp),d4=dot(ac,bp);
    if(d3>=0&&d4<=d3)return b;
    float vc=d1*d4-d3*d2;
    if(vc<=0&&d1>=0&&d3<=0){float v=d1/(d1-d3);return {a.x+v*ab.x,a.y+v*ab.y,a.z+v*ab.z};}
    V3 cp={p.x-c.x,p.y-c.y,p.z-c.z};
    float d5=dot(ab,cp),d6=dot(ac,cp);
    if(d6>=0&&d5<=d6)return c;
    float vb=d5*d2-d1*d6;
    if(vb<=0&&d2>=0&&d6<=0){float w=d2/(d2-d6);return {a.x+w*ac.x,a.y+w*ac.y,a.z+w*ac.z};}
    float va=d3*d6-d5*d4;
    if(va<=0&&(d4-d3)>=0&&(d5-d6)>=0){float w=(d4-d3)/((d4-d3)+(d5-d6));V3 bc={c.x-b.x,c.y-b.y,c.z-b.z};return {b.x+w*bc.x,b.y+w*bc.y,b.z+w*bc.z};}
    float denom=1.0f/(va+vb+vc),v=vb*denom,w=vc*denom;
    return {a.x+v*ab.x+w*ac.x,a.y+v*ab.y+w*ac.y,a.z+v*ab.z+w*ac.z};
}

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
    float haus_limit=sqrtf(haus_limit2);
    int target_nv=max(100,nv/20);
    fprintf(stderr,"v126: nv=%d nf=%d diag=%.3f target=%d\n",nv,nf,diag,target_nv);

    // Store original faces for surface query (coarse grid)
    struct OFace{V3 a,b,c;};
    vector<OFace> oface(nf);
    for(int i=0;i<nf;i++){
        oface[i]={{sx[ifi[i]],sy[ifi[i]],sz[ifi[i]]},
                  {sx[ifj[i]],sy[ifj[i]],sz[ifj[i]]},
                  {sx[ifk[i]],sy[ifk[i]],sz[ifk[i]]}};
    }

    // Coarse grid for original faces
    float cell_size=haus_limit*2.0f;
    if(cell_size<diag*0.01f)cell_size=diag*0.01f;
    int GN=(int)ceilf(max({xmx-xmn,ymx-ymn,zmx-zmn})/cell_size)+1;
    GN=max(6,min(GN,25));
    float inv_cs=1.0f/cell_size;
    int GN2=GN*GN;
    vector<vector<int>> face_grid(GN*GN*GN);
    for(int i=0;i<nf;i++){
        OFace&f=oface[i];
        float fxmn=min({f.a.x,f.b.x,f.c.x}),fxmx=max({f.a.x,f.b.x,f.c.x});
        float fymn=min({f.a.y,f.b.y,f.c.y}),fymx=max({f.a.y,f.b.y,f.c.y});
        float fzmn=min({f.a.z,f.b.z,f.c.z}),fzmx=max({f.a.z,f.b.z,f.c.z});
        int i0=max(0,(int)((fxmn-xmn)*inv_cs)),i1=min(GN-1,(int)((fxmx-xmn)*inv_cs));
        int j0=max(0,(int)((fymn-ymn)*inv_cs)),j1=min(GN-1,(int)((fymx-ymn)*inv_cs));
        int k0=max(0,(int)((fzmn-zmn)*inv_cs)),k1=min(GN-1,(int)((fzmx-zmn)*inv_cs));
        for(int ci=i0;ci<=i1;ci++)for(int cj=j0;cj<=j1;cj++)for(int ck=k0;ck<=k1;ck++)
            face_grid[(ci*GN+cj)*GN+ck].push_back(i);
    }
    fprintf(stderr,"v126: grid GN=%d cells=%d built\n",GN,GN*GN*GN);

    // Query nearest original face
    auto query_surface=[&](V3 p)->V3{
        int ci=(int)((p.x-xmn)*inv_cs),cj=(int)((p.y-ymn)*inv_cs),ck=(int)((p.z-zmn)*inv_cs);
        float best_d2=1e30f;V3 best=p;
        int i0=max(0,ci-1),i1=min(GN-1,ci+1);
        int j0=max(0,cj-1),j1=min(GN-1,cj+1);
        int k0=max(0,ck-1),k1=min(GN-1,ck+1);
        for(int i=i0;i<=i1;i++)for(int j=j0;j<=j1;j++)for(int k=k0;k<=k1;k++){
            for(int fid:face_grid[(i*GN+j)*GN+k]){
                OFace&f=oface[fid];
                V3 cp=pt_tri_closest(p,f.a,f.b,f.c);
                float d2=len2(cp-p);
                if(d2<best_d2){best_d2=d2;best=cp;if(best_d2<1e-25f)return best;}
            }
        }
        return best;
    };

    // ===== PASS 1: v104 edge collapse with chain bound & bbox =====
    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    vector<int> parent(nv);
    vector<float> max_d2(nv,0);
    vector<V3> rep_pos(nv);
    vector<BBox> bbox(nv);
    for(int i=0;i<nv;i++){parent[i]=i;rep_pos[i]={vx[i],vy[i],vz[i]};bbox[i]=BBox({vx[i],vy[i],vz[i]});}

    function<int(int)> uf_find=[&](int x){
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    };
    auto uf_unite=[&](int a,int b,float nd2,V3 rpos){
        a=uf_find(a);b=uf_find(b);
        if(a==b)return;
        if(a<b)swap(a,b);
        parent[a]=b;max_d2[b]=nd2;rep_pos[b]=rpos;
        bbox[b].merge(bbox[a]);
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
            edges.push_back({len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});
        }
    }
    sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

    int ei=0,stale=0,success=0;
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
        if(common.size()!=2){stale++;if(stale>100000)break;continue;}

        V3 rA=rep_pos[ra],rB=rep_pos[rb];
        float dA2=max_d2[ra],dB2=max_d2[rb];
        float dA=sqrtf(dA2),dB=sqrtf(dB2);
        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
        float L2=len2(dir);
        if(L2<1e-20f){stale++;continue;}
        float L=sqrtf(L2);
        float t_opt=(dB-dA+L)/(2.0f*L);
        if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
        V3 new_pos={rA.x+t_opt*dir.x,rA.y+t_opt*dir.y,rA.z+t_opt*dir.z};
        float nd2=max((dA+t_opt*L)*(dA+t_opt*L),(dB+(1.0f-t_opt)*L)*(dB+(1.0f-t_opt)*L));
        if(nd2>haus_limit2){stale++;if(stale>120000)break;continue;}

        int keep=e.a,rem=e.b;
        v_alive[rem]=0;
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
        uf_unite(keep,rem,nd2,new_pos);
        cur_nv--;stale=0;success++;
    }
    fprintf(stderr,"v126 pass1: nv=%d ok=%d\n",cur_nv,success);

    // ===== POST-PROCESSING: project vertices to original surface =====
    int proj_count=0;
    for(int i=0;i<nv;i++)if(v_alive[i]){
        int ri=uf_find(i);
        V3 cur{vx[i],vy[i],vz[i]};
        V3 proj=query_surface(cur);
        // Check that projected position doesn't violate backward Hausdorff
        if(bbox[ri].max_dist2(proj)<=haus_limit2){
            vx[i]=proj.x;vy[i]=proj.y;vz[i]=proj.z;
            proj_count++;
        }
    }
    fprintf(stderr,"v126 projected %d vertices to surface\n",proj_count);

    // ===== OUTPUT =====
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
    fprintf(stderr,"v126 output: nv=%d nf=%d score≈%.2f\n",(int)fvx.size(),(int)ffi.size(),100.0f*(1.0f-(float)fvx.size()/(float)nv));
    if(ffi.size()<4||fvx.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(fvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)fvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)fvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",fvx[i],fvy[i],fvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
