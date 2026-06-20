// IMC 2026 v117 - HYBRID: chain bound (fast) + surface distance for borderline
// Primary check: v104's chain bound (vertex-to-vertex, fast)
// Secondary check: when chain bound rejects, compute exact point-to-face distance
// via spatial hash. If surface distance < haus_limit, accept the collapse.
// Should get more collapses than v104 while being faster than pure surface approach.
// Grid: cell_size = haus_limit (G≈20), flat array for speed.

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
    for(int i=0;i<nv;++i){while(*p&&*p<=' ')++p;++p;vx[i]=(float)strtod(p,&p);vy[i]=(float)strtod(p,&p);vz[i]=(float)strtod(p,&p);}
    for(int i=0;i<nf;++i){while(*p&&*p<=' ')++p;++p;fi[i]=(int)strtol(p,&p,10)-1;fj[i]=(int)strtol(p,&p,10)-1;fk[i]=(int)strtol(p,&p,10)-1;}
}

// Fast point-to-triangle squared distance
inline float pt_tri_dist2(V3 p,V3 a,V3 b,V3 c){
    V3 ab={b.x-a.x,b.y-a.y,b.z-a.z},ac={c.x-a.x,c.y-a.y,c.z-a.z},ap={p.x-a.x,p.y-a.y,p.z-a.z};
    float d1=dot(ab,ap),d2=dot(ac,ap);
    if(d1<=0&&d2<=0)return ap.x*ap.x+ap.y*ap.y+ap.z*ap.z;
    V3 bp={p.x-b.x,p.y-b.y,p.z-b.z};
    float d3=dot(ab,bp),d4=dot(ac,bp);
    if(d3>=0&&d4<=d3)return bp.x*bp.x+bp.y*bp.y+bp.z*bp.z;
    float vc=d1*d4-d3*d2;
    if(vc<=0&&d1>=0&&d3<=0){float v=d1/(d1-d3);V3 cp2={a.x+v*ab.x,a.y+v*ab.y,a.z+v*ab.z};V3 d={p.x-cp2.x,p.y-cp2.y,p.z-cp2.z};return d.x*d.x+d.y*d.y+d.z*d.z;}
    V3 cp={p.x-c.x,p.y-c.y,p.z-c.z};
    float d5=dot(ab,cp),d6=dot(ac,cp);
    if(d6>=0&&d5<=d6)return cp.x*cp.x+cp.y*cp.y+cp.z*cp.z;
    float vb=d5*d2-d1*d6;
    if(vb<=0&&d2>=0&&d6<=0){float w=d2/(d2-d6);V3 cp2={a.x+w*ac.x,a.y+w*ac.y,a.z+w*ac.z};V3 d={p.x-cp2.x,p.y-cp2.y,p.z-cp2.z};return d.x*d.x+d.y*d.y+d.z*d.z;}
    float va=d3*d6-d5*d4;
    if(va<=0&&(d4-d3)>=0&&(d5-d6)>=0){float w=(d4-d3)/((d4-d3)+(d5-d6));V3 bc={c.x-b.x,c.y-b.y,c.z-b.z};V3 cp2={b.x+w*bc.x,b.y+w*bc.y,b.z+w*bc.z};V3 d={p.x-cp2.x,p.y-cp2.y,p.z-cp2.z};return d.x*d.x+d.y*d.y+d.z*d.z;}
    float denom=1.0f/(va+vb+vc),v=vb*denom,w=vc*denom;
    V3 cp2={a.x+v*ab.x+w*ac.x,a.y+v*ab.y+w*ac.y,a.z+v*ab.z+w*ac.z};
    V3 d={p.x-cp2.x,p.y-cp2.y,p.z-cp2.z};return d.x*d.x+d.y*d.y+d.z*d.z;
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
    fprintf(stderr,"v117: nv=%d nf=%d diag=%.3f target=%d limit=%.4f\n",nv,nf,diag,target_nv,haus_limit);

    // ---- Store original faces for surface distance queries ----
    struct OFace{V3 a,b,c;};
    vector<OFace> oface(nf);
    for(int i=0;i<nf;i++){
        oface[i]={{sx[ifi[i]],sy[ifi[i]],sz[ifi[i]]},
                  {sx[ifj[i]],sy[ifj[i]],sz[ifj[i]]},
                  {sx[ifk[i]],sy[ifk[i]],sz[ifk[i]]}};
    }

    // ---- Build spatial hash grid for original faces (flat array, G≈20) ----
    float cell_size=haus_limit;
    if(cell_size<diag*0.01f)cell_size=diag*0.01f;
    float pad=cell_size*0.01f;
    int GN=(int)ceilf(max({xmx-xmn,ymx-ymn,zmx-zmn})/cell_size)+1;
    GN=max(8,min(GN,50));
    float inv_cs=1.0f/cell_size;
    int GN2=GN*GN, GN3=GN2*GN;
    vector<vector<int>> grid(GN3);
    for(int i=0;i<nf;i++){
        OFace&f=oface[i];
        float fxmn=min({f.a.x,f.b.x,f.c.x}),fxmx=max({f.a.x,f.b.x,f.c.x});
        float fymn=min({f.a.y,f.b.y,f.c.y}),fymx=max({f.a.y,f.b.y,f.c.y});
        float fzmn=min({f.a.z,f.b.z,f.c.z}),fzmx=max({f.a.z,f.b.z,f.c.z});
        int i0=max(0,(int)((fxmn-xmn-pad)*inv_cs)),i1=min(GN-1,(int)((fxmx-xmn+pad)*inv_cs));
        int j0=max(0,(int)((fymn-ymn-pad)*inv_cs)),j1=min(GN-1,(int)((fymx-ymn+pad)*inv_cs));
        int k0=max(0,(int)((fzmn-zmn-pad)*inv_cs)),k1=min(GN-1,(int)((fzmx-zmn+pad)*inv_cs));
        for(int ci=i0;ci<=i1;ci++)for(int cj=j0;cj<=j1;cj++)for(int ck=k0;ck<=k1;ck++){
            grid[ci*GN2+cj*GN+ck].push_back(i);
        }
    }
    fprintf(stderr,"v117: grid %d^3 cell=%.4f cells=%d faces=%d\n",GN,cell_size,GN3,nf);

    // Surface distance query: bounded box search
    auto query_surf_dist2=[&](V3 p)->float{
        int ci=(int)((p.x-xmn)*inv_cs),cj=(int)((p.y-ymn)*inv_cs),ck=(int)((p.z-zmn)*inv_cs);
        int search_r=(int)ceilf(haus_limit*inv_cs)+1;
        search_r=min(search_r,GN/2);
        int i0=max(0,ci-search_r),i1=min(GN-1,ci+search_r);
        int j0=max(0,cj-search_r),j1=min(GN-1,cj+search_r);
        int k0=max(0,ck-search_r),k1=min(GN-1,ck+search_r);
        float best=1e30f;
        for(int i=i0;i<=i1;i++){
            int base_i=i*GN2;
            for(int j=j0;j<=j1;j++){
                int base=base_i+j*GN;
                for(int k=k0;k<=k1;k++){
                    vector<int>&cell=grid[base+k];
                    if(cell.empty())continue;
                    for(int fid:cell){
                        OFace&f=oface[fid];
                        float d2=pt_tri_dist2(p,f.a,f.b,f.c);
                        if(d2<best){best=d2;if(best<1e-20f)return 0;}
                    }
                }
            }
        }
        return best;
    };

    fprintf(stderr,"v117: grid built, starting collapse\n");

    // ---- Edge collapse (v104 core) ----
    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    // Union-Find for chain bound
    vector<int> parent(nv);
    vector<float> max_d2(nv,0);
    vector<V3> rep_pos(nv);
    for(int i=0;i<nv;i++){parent[i]=i;rep_pos[i]={vx[i],vy[i],vz[i]};}

    function<int(int)> uf_find=[&](int x){
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    };
    auto uf_unite=[&](int a,int b,float nd2,V3 rpos){
        a=uf_find(a);b=uf_find(b);
        if(a==b)return;
        if(a<b)swap(a,b);
        parent[a]=b;
        max_d2[b]=nd2;
        rep_pos[b]=rpos;
    };

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;

    // Build edges sorted by length
    struct Edge{float cost;int a;int b;};
    vector<Edge> edges;
    unordered_set<uint64_t,KH> edge_set;

    auto add_edges=[&](){
        edges.clear();edge_set.clear();
        for(int i=0;i<nf;i++){
            if(!f_alive[i])continue;
            int a=fi[i],b=fj[i],c=fk[i];
            if(!v_alive[a]||!v_alive[b]||!v_alive[c])continue;
            for(int k=0;k<3;k++){
                int u=a,v=b;if(k==1){u=b;v=c;}if(k==2){u=c;v=a;}
                if(u>v)swap(u,v);
                uint64_t key=((uint64_t)(uint32_t)u<<32)|v;
                if(edge_set.count(key))continue;
                edge_set.insert(key);
                float dx=vx[u]-vx[v],dy=vy[u]-vy[v],dz=vz[u]-vz[v];
                edges.push_back({dx*dx+dy*dy+dz*dz,u,v});
            }
        }
        sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});
    };
    add_edges();

    int ei=0,stale=0,success=0,reject_chain=0,reject_link=0,surf_saved=0;
    int surf_queries=0;

    ei=0;stale=0;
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
        n_a.erase(e.a);n_a.erase(e.b);
        n_b.erase(e.a);n_b.erase(e.b);
        vector<int> common;
        for(int v:n_a)if(n_b.count(v))common.push_back(v);
        if(common.size()!=2){reject_link++;stale++;if(stale>100000)break;continue;}

        // Optimal blend position
        V3 rA=rep_pos[ra],rB=rep_pos[rb];
        float dA2=max_d2[ra],dB2=max_d2[rb];
        float dA=sqrtf(dA2),dB=sqrtf(dB2);
        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
        float L2=len2(dir);
        if(L2<1e-20f){stale++;if(stale>100000)break;continue;}
        float L=sqrtf(L2);
        float t_opt=(dB-dA+L)/(2.0f*L);
        if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
        V3 new_pos={rA.x+t_opt*(rB.x-rA.x),rA.y+t_opt*(rB.y-rA.y),rA.z+t_opt*(rB.z-rA.z)};
        float ndA=dA+t_opt*L,ndB=dB+(1.0f-t_opt)*L;
        float nd2=max(ndA*ndA,ndB*ndB);

        // PRIMARY CHECK: chain bound (fast)
        if(nd2>haus_limit2){
            // SECONDARY CHECK: exact surface distance
            surf_queries++;
            float surf_d2=query_surf_dist2(new_pos);
            float new_max_d2=max({dA2,dB2,surf_d2});
            if(new_max_d2>haus_limit2){reject_chain++;stale++;if(stale>100000)break;continue;}
            nd2=new_max_d2;
            surf_saved++;
        }

        // Collapse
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
        vector<int> clean_vf;
        for(int fid:vf[keep])if(f_alive[fid]){
            int a=fi[fid],b=fj[fid],c=fk[fid];
            V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
            if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;else clean_vf.push_back(fid);
        }
        vf[keep].swap(clean_vf);
        uf_unite(keep,rem,nd2,new_pos);
        cur_nv--;stale=0;success++;
        if(success%1000==0)fprintf(stderr,"v117: nv=%d ok=%d c_rej=%d l_rej=%d s_saved=%d q=%d\n",cur_nv,success,reject_chain,reject_link,surf_saved,surf_queries);
    }

    fprintf(stderr,"v117: final nv=%d ok=%d c_rej=%d s_saved=%d q=%d\n",cur_nv,success,reject_chain,surf_saved,surf_queries);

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
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(!seen.count(key)){seen.insert(key);dfi.push_back(ofi[i]);dfj.push_back(ofj[i]);dfk.push_back(ofk[i]);}
    }
    ofi.swap(dfi);ofj.swap(dfj);ofk.swap(dfk);

    vector<char> used(ovx.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> rmap2(ovx.size(),-1);
    vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)ovx.size();i++)if(used[i]){rmap2[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=rmap2[ofi[i]],b=rmap2[ofj[i]],c=rmap2[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
    }
    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);

    float score_est=100.0f*(1.0f-(float)ovx.size()/(float)nv);
    fprintf(stderr,"v117 output: nv=%d nf=%d score_est=%.2f\n",(int)ovx.size(),(int)ofi.size(),score_est);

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
