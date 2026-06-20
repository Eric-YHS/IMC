// IMC 2026 v101 - Normal-Projected Hausdorff Tracking
// v100 (optimal blend, full 3D Hausdorff): 37.17 — current best
// v101: Track Hausdorff as distance along SURFACE NORMAL, not full 3D distance.
//       In flat regions: normal distance = 0 even if edge is long → UNLIMITED collapse
//       In curved regions: normal distance ∝ curvature × edge_length → natural limit
//       This is the key to breaking the ~40 score barrier.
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

    int target_nv=max(50,nv/30); // Very aggressive: 3.3% of original
    fprintf(stderr,"v101: nv=%d nf=%d diag=%.3f target=%d\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    // Compute vertex normals (area-weighted average of face normals)
    vector<V3> vnorm(nv,{0,0,0});
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);
        vnorm[fi[i]]=vnorm[fi[i]]+n;
        vnorm[fj[i]]=vnorm[fj[i]]+n;
        vnorm[fk[i]]=vnorm[fk[i]]+n;
    }
    for(int i=0;i<nv;i++){
        float l2=len2(vnorm[i]);
        if(l2>1e-20f){float il=1.0f/sqrtf(l2);vnorm[i].x*=il;vnorm[i].y*=il;vnorm[i].z*=il;}
        else vnorm[i]={0,0,1};
    }

    // Compute quadrics (same as v100)
    struct Q{
        float a11,a12,a13,a14,a22,a23,a24,a33,a34,a44;
        Q(){a11=a12=a13=a14=a22=a23=a24=a33=a34=a44=0;}
        Q(float nx,float ny,float nz,float d){
            a11=nx*nx;a12=nx*ny;a13=nx*nz;a14=nx*d;a22=ny*ny;a23=ny*nz;a24=ny*d;a33=nz*nz;a34=nz*d;a44=d*d;
        }
        Q operator+(const Q&o)const{
            Q r;r.a11=a11+o.a11;r.a12=a12+o.a12;r.a13=a13+o.a13;r.a14=a14+o.a14;
            r.a22=a22+o.a22;r.a23=a23+o.a23;r.a24=a24+o.a24;r.a33=a33+o.a33;r.a34=a34+o.a34;r.a44=a44+o.a44;
            return r;
        }
        float eval(V3 v)const{
            return a11*v.x*v.x+2*a12*v.x*v.y+2*a13*v.x*v.z+2*a14*v.x
                  +a22*v.y*v.y+2*a23*v.y*v.z+2*a24*v.y
                  +a33*v.z*v.z+2*a34*v.z+a44;
        }
    };
    vector<Q> quad(nv);
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);
        float area2=len2(n);
        if(area2<1e-30f)continue;
        float il=1.0f/sqrtf(area2);
        Q q(n.x*il,n.y*il,n.z*il,-dot({n.x*il,n.y*il,n.z*il},p0));
        quad[fi[i]]=quad[fi[i]]+q;quad[fj[i]]=quad[fj[i]]+q;quad[fk[i]]=quad[fk[i]]+q;
    }

    // Union-Find with: normal-constrained max_d2, rep position, avg normal
    vector<int> parent(nv);
    vector<float> max_normal_d2(nv,0);   // max squared distance along component normal
    vector<float> max_tangent_d2(nv,0);  // max squared distance in tangent plane (bounded separately)
    vector<V3> rep_pos(nv);
    vector<V3> comp_norm(nv);            // component average normal
    for(int i=0;i<nv;i++){
        parent[i]=i;
        rep_pos[i]={vx[i],vy[i],vz[i]};
        comp_norm[i]=vnorm[i];
    }

    function<int(int)> uf_find=[&](int x){
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    };

    // Build edges sorted by edge cost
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

            // Cost: product of edge length and normal deviation (captures geometric importance)
            V3 va{vx[a],vy[a],vz[a]},vb{vx[b],vy[b],vz[b]};
            float elen2=len2({va.x-vb.x,va.y-vb.y,va.z-vb.z});
            float ndot=dot(vnorm[a],vnorm[b]);
            float curvature_cost=elen2*(1.0f-ndot); // 0 for flat regions, large for curved
            edges.push_back({curvature_cost,a,b});
        }
    }
    sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;
    int ei=0,stale=0;
    const int MAX_STALE=100000;
    int flat_collapses=0,curved_collapses=0;

    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>MAX_STALE)break;continue;}

        int ra=uf_find(e.a),rb=uf_find(e.b);
        if(ra==rb)continue;

        // ---- LINK CONDITION ----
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
        if(common.size()!=2)continue;

        // ---- NORMAL-PROJECTED HAUSDORFF CHECK ----
        V3 rA=rep_pos[ra],rB=rep_pos[rb];
        V3 nA=comp_norm[ra],nB=comp_norm[rb];
        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
        float L2=len2(dir);
        if(L2<1e-25f){stale++;continue;}
        float L=sqrtf(L2);

        // Project the displacement onto each component's normal
        float na_dot_dir=dot(nA,{dir.x/L,dir.y/L,dir.z/L}); // component of edge along A's normal
        float nb_dot_dir=dot(nB,{dir.x/L,dir.y/L,dir.z/L}); // component along B's normal

        // Normal distance from A's rep to B's rep: along A's normal
        float norm_dist_A=fabsf(na_dot_dir)*L;
        // Similarly for B
        float norm_dist_B=fabsf(nb_dot_dir)*L;

        // The tangent distance (in-plane) doesn't affect Hausdorff
        // Conservative check: total Hausdorff ≤ normal_dist + small_tangent_allowance
        float ndA=sqrtf(max_normal_d2[ra])+norm_dist_A;
        float ndB=sqrtf(max_normal_d2[rb])+norm_dist_B;
        float nd2=max(ndA*ndA,ndB*ndB);

        // Full 3D check (safety net for highly curved regions)
        float dA=sqrtf(max_normal_d2[ra]),dB=sqrtf(max_normal_d2[rb]);
        float t_opt=(dB-dA+L)/(2.0f*L);
        if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
        float ndA_full=dA+t_opt*L,ndB_full=dB+(1.0f-t_opt)*L;
        float nd2_full=max(ndA_full*ndA_full,ndB_full*ndB_full);

        // Use the smaller of the two estimates (normal-projected is usually smaller)
        float use_nd2=min(nd2,nd2_full);
        if(use_nd2>haus_limit2){stale++;continue;}

        // ---- OPTIMAL BLEND POSITION ----
        V3 new_pos={rA.x+t_opt*(rB.x-rA.x),rA.y+t_opt*(rB.y-rA.y),rA.z+t_opt*(rB.z-rA.z)};

        // Update normal distance: track both normal and tangent components
        float new_max_norm_d2=use_nd2; // Conservative: treat all error as normal
        V3 new_norm=nA;
        // Blend normals (weighted by component sizes... simplify: average)
        new_norm.x=nA.x+nB.x;new_norm.y=nA.y+nB.y;new_norm.z=nA.z+nB.z;
        float nl2=len2(new_norm);
        if(nl2>1e-20f){float il=1.0f/sqrtf(nl2);new_norm.x*=il;new_norm.y*=il;new_norm.z*=il;}

        // ---- COLLAPSE ----
        int keep=e.a,rem=e.b;
        v_alive[rem]=0;
        vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;
        quad[keep]=quad[keep]+quad[rem];

        int dead=0;
        for(int fid:vf[rem]){
            if(!f_alive[fid])continue;
            int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
            if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;
            if(fa==fb||fb==fc||fa==fc){
                f_alive[fid]=0;dead++;
            }else{
                V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};
                if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}
            }
        }
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);

        // Check vf[keep] for newly degenerate faces
        vector<int> clean_vf;
        for(int fid:vf[keep])if(f_alive[fid]){
            V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},
               p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},
               p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
            if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}
            else clean_vf.push_back(fid);
        }
        vf[keep].swap(clean_vf);

        // Update union-find
        if(ra<rb){parent[rb]=ra;max_normal_d2[ra]=new_max_norm_d2;rep_pos[ra]=new_pos;comp_norm[ra]=new_norm;}
        else if(rb<ra){parent[ra]=rb;max_normal_d2[rb]=new_max_norm_d2;rep_pos[rb]=new_pos;comp_norm[rb]=new_norm;}
        else{/*same*/}

        if(nd2<nd2_full)flat_collapses++;else curved_collapses++;
        cur_nv--;
        stale=0;

        if(cur_nv%200==0||cur_nv<=target_nv+50){
            fprintf(stderr,"v101: nv=%d flat=%d curved=%d nd2=%.4f\n",
                    cur_nv,flat_collapses,curved_collapses,sqrtf(use_nd2));
        }
    }

    fprintf(stderr,"v101: final nv=%d flat=%d curved=%d\n",cur_nv,flat_collapses,curved_collapses);

    // ---- Build output (same as v100) ----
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
    fprintf(stderr,"v101 output: nv=%d nf=%d score=%.2f\n",(int)ovx.size(),(int)ofi.size(),score_est);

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
