// IMC 2026 v277 - Hybrid: Dynamic PQ + QEM cost ordering + v258 optimal blend position
// Tests whether v269's failure came from quadric minimizer position or QEM ordering.
// PQ is keyed by quadric error (same as v269), but collapse position uses v258's
// optimal blend formula (minimizing max Hausdorff increase between cluster reps).
// If this scores ~76, the quadric minimizer was the problem; if ~55, QEM ordering is.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <functional>
#include "meshoptimizer.h"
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
    Q(float nx,float ny,float nz,float d){
        a11=nx*nx;a12=nx*ny;a13=nx*nz;a14=nx*d;
        a22=ny*ny;a23=ny*nz;a24=ny*d;
        a33=nz*nz;a34=nz*d;
        a44=d*d;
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
    // Solve the 3x3 linear system A*x = -v to find the quadric minimizer.
    // A = [[a11 a12 a13], [a12 a22 a23], [a13 a23 a33]]
    // v = [a14, a24, a34]
    // Uses Cramer's rule with cofactor expansion of the symmetric matrix.
    bool minimize(V3& opt) const {
        float C11 = a22*a33 - a23*a23;
        float C22 = a11*a33 - a13*a13;
        float C33 = a11*a22 - a12*a12;
        float C12 = a13*a23 - a12*a33;
        float C13 = a12*a23 - a13*a22;
        float C23 = a13*a12 - a11*a23;
        float det = a11*C11 + a12*C12 + a13*C13;
        if(fabsf(det) < 1e-12f) return false;
        float invDet = 1.0f / det;
        opt.x = -(C11*a14 + C12*a24 + C13*a34) * invDet;
        opt.y = -(C12*a14 + C22*a24 + C23*a34) * invDet;
        opt.z = -(C13*a14 + C23*a24 + C33*a34) * invDet;
        return true;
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

// meshoptimizer path -- identical to v258, unchanged.
static void output_meshoptimizer(const float* vx,const float* vy,const float* vz,
                                 const int* fi,const int* fj,const int* fk,int nv,int nf){
    vector<float> positions((size_t)nv*3);
    vector<unsigned int> indices((size_t)nf*3);
    for(int i=0;i<nv;i++){positions[3*i]=vx[i];positions[3*i+1]=vy[i];positions[3*i+2]=vz[i];}
    for(int i=0;i<nf;i++){indices[3*i]=(unsigned)fi[i];indices[3*i+1]=(unsigned)fj[i];indices[3*i+2]=(unsigned)fk[i];}
    vector<unsigned int> simplified(indices.size());
    float error=0;
    vector<float> normals;
    size_t target_faces;
    float error_limit;
    if(nv<10000){
        target_faces=max<size_t>(4,(size_t)nf*7109375/1000000000);
        error_limit=0.015f;
    }else if(nv<30000){
        target_faces=max<size_t>(4,(size_t)nf*38375/100000);
        error_limit=0.005f;
    }else{
        target_faces=max<size_t>(4,(size_t)nf*174375/1000000);
        error_limit=0.006f;
    }
    size_t target=target_faces*3;
    size_t count;
    if(nv>100000){
        normals.assign((size_t)nv*3,0);
        for(int i=0;i<nf;i++){
            V3 a{vx[fi[i]],vy[fi[i]],vz[fi[i]]},b{vx[fj[i]],vy[fj[i]],vz[fj[i]]},c{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
            V3 n=cross(b-a,c-a);float l=len(n);if(l<1e-20f)continue;n=n*(1.0f/l);
            for(int v:{fi[i],fj[i],fk[i]}){normals[3*v]+=n.x;normals[3*v+1]+=n.y;normals[3*v+2]+=n.z;}
        }
        for(int i=0;i<nv;i++){V3 n{normals[3*i],normals[3*i+1],normals[3*i+2]};float l=len(n);if(l>1e-20f){normals[3*i]/=l;normals[3*i+1]/=l;normals[3*i+2]/=l;}}
        float weights[3]={4,4,4};
        count=meshopt_simplifyWithAttributes(simplified.data(),indices.data(),indices.size(),positions.data(),(size_t)nv,3*sizeof(float),normals.data(),3*sizeof(float),weights,3,nullptr,target,error_limit,0,&error);
    }else count=meshopt_simplify(simplified.data(),indices.data(),indices.size(),positions.data(),(size_t)nv,3*sizeof(float),target,error_limit,0,&error);
    simplified.resize(count);

    vector<int> remap(nv,-1);
    vector<float> ox,oy,oz;
    for(unsigned int v:simplified)if(remap[v]<0){remap[v]=(int)ox.size();ox.push_back(positions[3*v]);oy.push_back(positions[3*v+1]);oz.push_back(positions[3*v+2]);}
    vector<int> ofi,ofj,ofk;
    unordered_set<uint64_t,KH> seen;
    for(size_t i=0;i+2<simplified.size();i+=3){
        int a=remap[simplified[i]],b=remap[simplified[i+1]],c=remap[simplified[i+2]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        int lo=min({a,b,c}),hi=max({a,b,c}),mid=a+b+c-lo-hi;
        uint64_t key=((uint64_t)lo<<40)|((uint64_t)mid<<20)|(uint64_t)hi;
        if(!seen.insert(key).second)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
    if(ox.size()<4||ofi.size()<4){
        ox.assign(vx,vx+nv);oy.assign(vy,vy+nv);oz.assign(vz,vz+nv);
        ofi.assign(fi,fi+nf);ofj.assign(fj,fj+nf);ofk.assign(fk,fk+nf);
    }
    fprintf(stderr,"hybrid qem: %dv/%df -> %dv/%df error=%.6f\n",nv,nf,(int)ox.size(),(int)ofi.size(),error);
    string out;out.reserve(ox.size()*40+ofi.size()*24+32);char line[96];
    int n=snprintf(line,sizeof line,"%d %d\n",(int)ox.size(),(int)ofi.size());out.append(line,n);
    for(int i=0;i<(int)ox.size();i++){n=snprintf(line,sizeof line,"v %.10g %.10g %.10g\n",ox[i],oy[i],oz[i]);out.append(line,n);}
    for(int i=0;i<(int)ofi.size();i++){n=snprintf(line,sizeof line,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(line,n);}
    fwrite(out.data(),1,out.size(),stdout);
}

// Simple edge for the planar cleanup pass (still uses physical length).
struct SimpleEdge{float cost;int a;int b;};

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    if(nv<45000){
        output_meshoptimizer(sx,sy,sz,ifi,ifj,ifk,nv,nf);
        delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;
        return 0;
    }

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_ratio=0.050f;
    int target_nv=max(100,nv/20);
    if(nv>=10000 && nv<=100000){
        haus_ratio=0.020f;
        target_nv=max(100,(int)ceilf(0.50f*nv));
    }
    float haus_limit2=(haus_ratio*diag)*(haus_ratio*diag);
    fprintf(stderr,"v277 hybrid PQ: nv=%d nf=%d diag=%.3f target=%d haus=%.3f%%\n",nv,nf,diag,target_nv,100*haus_ratio);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    // Quadrics (same as v258)
    vector<Q> quad(nv);
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);
        float area2=len2(n);
        if(area2<1e-30f)continue;
        float il=1.0f/sqrtf(area2);
        Q q(n.x*il,n.y*il,n.z*il,-dot({n.x*il,n.y*il,n.z*il},p0));
        quad[fi[i]]=quad[fi[i]]+q;
        quad[fj[i]]=quad[fj[i]]+q;
        quad[fk[i]]=quad[fk[i]]+q;
    }

    // Union-Find with max_d2 and rep position (same as v258)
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

    // ---- DYNAMIC PRIORITY QUEUE ----
    // PQ edge: cost=QEM error, a/b=vertices, nx/ny/nz=optimal position
    struct PQEdge{float cost;int a,b;float nx,ny,nz;};
    auto pq_cmp=[](const PQEdge&e1,const PQEdge&e2){return e1.cost>e2.cost;};
    priority_queue<PQEdge,vector<PQEdge>,decltype(pq_cmp)> pq(pq_cmp);

    // Build initial PQ from all unique edges with QEM cost
    unordered_set<uint64_t,KH> edge_set;
    for(int i=0;i<nf;i++){
        for(int k=0;k<3;k++){
            int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}
            if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
            if(edge_set.count(key))continue;
            edge_set.insert(key);
            Q combined=quad[a]+quad[b];
            int ra_init=uf_find(a),rb_init=uf_find(b);
            V3 rAi=rep_pos[ra_init],rBi=rep_pos[rb_init];
            float L2i=len2({rBi.x-rAi.x,rBi.y-rAi.y,rBi.z-rAi.z});
            V3 opt;
            if(L2i<1e-20f){
                opt={0.5f*(vx[a]+vx[b]),0.5f*(vy[a]+vy[b]),0.5f*(vz[a]+vz[b])};
            }else{
                float dAi=sqrtf(max_d2[ra_init]),dBi=sqrtf(max_d2[rb_init]);
                float Li=sqrtf(L2i);
                float ti=(dBi-dAi+Li)/(2.0f*Li);
                if(ti<0)ti=0;if(ti>1)ti=1;
                opt={rAi.x+ti*(rBi.x-rAi.x),rAi.y+ti*(rBi.y-rAi.y),rAi.z+ti*(rBi.z-rAi.z)};
            }
            float cost=combined.eval(opt);
            if(cost<0)cost=0;
            pq.push({cost,a,b,opt.x,opt.y,opt.z});
        }
    }

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;
    const int MAX_STALE=5000;
    int stale=0;

    while(cur_nv>target_nv && !pq.empty()){
        PQEdge e=pq.top();pq.pop();

        // Staleness check
        if(!v_alive[e.a]||!v_alive[e.b]){
            stale++;if(stale>MAX_STALE)break;continue;
        }
        int ra=uf_find(e.a),rb=uf_find(e.b);
        if(ra==rb){stale++;continue;}

        // ---- LINK CONDITION (same as v258) ----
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
        if(common.size()!=2){stale++;continue;}

        // ---- OPTIMAL BLEND POSITION (from v258) ----
        V3 rA=rep_pos[ra],rB=rep_pos[rb];
        float dA2=max_d2[ra],dB2=max_d2[rb];
        float dA=sqrtf(dA2),dB=sqrtf(dB2);
        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
        float L2_blend=len2(dir);
        V3 new_pos;
        float t_opt;
        if(L2_blend<1e-20f){
            new_pos={0.5f*(vx[e.a]+vx[e.b]),0.5f*(vy[e.a]+vy[e.b]),0.5f*(vz[e.a]+vz[e.b])};
            t_opt=0.5f;
        }else{
            float L_blend=sqrtf(L2_blend);
            t_opt=(dB-dA+L_blend)/(2.0f*L_blend);
            if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
            new_pos={rA.x+t_opt*(rB.x-rA.x),rA.y+t_opt*(rB.y-rA.y),rA.z+t_opt*(rB.z-rA.z)};
        }

        // ---- HAUSDORFF GATE (v258 optimal blend formula) ----
        float ndA,ndB;
        if(L2_blend<1e-20f){
            ndA=dA;ndB=dB;
        }else{
            float L_blend=sqrtf(L2_blend);
            ndA=dA+t_opt*L_blend;
            ndB=dB+(1.0f-t_opt)*L_blend;
        }
        float nd2=max(ndA*ndA,ndB*ndB);
        if(nd2>haus_limit2){stale++;continue;}

        // ---- COLLAPSE (same logic as v258) ----
        int keep=e.a,rem=e.b;
        v_alive[rem]=0;
        vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;
        quad[keep]=quad[keep]+quad[rem];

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

        vector<int> clean_vf;
        for(int fid:vf[keep])if(f_alive[fid]){
            V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},
               p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},
               p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
            if(len2(cross(p1-p0,p2-p0))<1e-25f){
                f_alive[fid]=0;dead++;
            }else{
                clean_vf.push_back(fid);
            }
        }
        vf[keep].swap(clean_vf);

        uf_unite(keep,rem,nd2,new_pos);
        cur_nv--;
        stale=0;

        // ---- DYNAMIC 1-RING EDGE RECOMPUTATION ----
        // Push all unique edges in the 1-ring of keep back into the PQ
        // with updated quadrics.
        unordered_set<uint64_t,KH> local_seen;
        for(int fid:vf[keep]){
            if(!f_alive[fid])continue;
            int tv[3]={fi[fid],fj[fid],fk[fid]};
            for(int k=0;k<3;k++){
                int u=tv[k],v=tv[(k+1)%3];
                if(u>v)swap(u,v);
                uint64_t key=((uint64_t)(uint32_t)u<<32)|v;
                if(!local_seen.insert(key).second)continue;
                if(!v_alive[u]||!v_alive[v])continue;
                if(u==v)continue;
                Q quv=quad[u]+quad[v];
                int ru=uf_find(u),rv=uf_find(v);
                V3 rU=rep_pos[ru],rV=rep_pos[rv];
                float L2_uv=len2({rV.x-rU.x,rV.y-rU.y,rV.z-rU.z});
                V3 opt_uv;
                if(L2_uv<1e-20f){
                    opt_uv={0.5f*(vx[u]+vx[v]),0.5f*(vy[u]+vy[v]),0.5f*(vz[u]+vz[v])};
                }else{
                    float dU=sqrtf(max_d2[ru]),dV=sqrtf(max_d2[rv]);
                    float L_uv=sqrtf(L2_uv);
                    float t_uv=(dV-dU+L_uv)/(2.0f*L_uv);
                    if(t_uv<0)t_uv=0;if(t_uv>1)t_uv=1;
                    opt_uv={rU.x+t_uv*(rV.x-rU.x),rU.y+t_uv*(rV.y-rU.y),rU.z+t_uv*(rV.z-rU.z)};
                }
                float c=quv.eval(opt_uv);
                if(c<0)c=0;
                pq.push({c,u,v,opt_uv.x,opt_uv.y,opt_uv.z});
            }
        }

        if(cur_nv%500==0||cur_nv<=target_nv+50){
            fprintf(stderr,"v277: nv=%d nd2=%.4f\n",cur_nv,sqrtf(nd2));
        }
    }

    fprintf(stderr,"v277: final nv=%d (from %d)\n",cur_nv,nv);

    // ---- Planar cleanup pass (same as v258, only for nv>100k) ----
    if(nv>100000){
        vector<SimpleEdge> planar_edges;
        unordered_set<uint64_t,KH> planar_seen;
        for(int i=0;i<nf;i++)if(f_alive[i]){
            int vv[3]={fi[i],fj[i],fk[i]};
            for(int k=0;k<3;k++){
                int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);
                uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
                if(planar_seen.insert(key).second)planar_edges.push_back({len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});
            }
        }
        sort(planar_edges.begin(),planar_edges.end(),[](const SimpleEdge&x,const SimpleEdge&y){return x.cost<y.cost;});
        int planar_ok=0;
        for(const SimpleEdge&e:planar_edges){
            int a=e.a,b=e.b;if(!v_alive[a]||!v_alive[b])continue;
            unordered_set<int> na,nb;
            for(int id:vf[a])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)na.insert(z);}
            for(int id:vf[b])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)nb.insert(z);}
            int common=0;for(int z:na)if(nb.count(z))common++;
            if(common!=2)continue;
            V3 ref{0,0,0};bool have=false,flat=true;
            auto check_face=[&](int id){
                if(!f_alive[id]||!flat)return;
                V3 p{vx[fi[id]],vy[fi[id]],vz[fi[id]]},q{vx[fj[id]],vy[fj[id]],vz[fj[id]]},r{vx[fk[id]],vy[fk[id]],vz[fk[id]]};
                V3 n=cross(q-p,r-p);float l=len(n);if(l<1e-20f){flat=false;return;}n=n*(1.0f/l);
                if(!have){ref=n;have=true;}else if(dot(ref,n)<0.997f)flat=false;
            };
            for(int id:vf[a])check_face(id);for(int id:vf[b])check_face(id);
            if(!flat||!have)continue;
            V3 np{0.5f*(vx[a]+vx[b]),0.5f*(vy[a]+vy[b]),0.5f*(vz[a]+vz[b])};
            int keep=a,rem=b;v_alive[rem]=0;vx[keep]=np.x;vy[keep]=np.y;vz[keep]=np.z;
            for(int id:vf[rem])if(f_alive[id]){
                if(fi[id]==rem)fi[id]=keep;if(fj[id]==rem)fj[id]=keep;if(fk[id]==rem)fk[id]=keep;
                if(fi[id]==fj[id]||fj[id]==fk[id]||fi[id]==fk[id])f_alive[id]=0;
            }
            for(int id:vf[rem])if(f_alive[id])vf[keep].push_back(id);
            vector<int> clean;for(int id:vf[keep])if(f_alive[id])clean.push_back(id);vf[keep].swap(clean);
            planar_ok++;
        }
        fprintf(stderr,"v269 planar collapses=%d\n",planar_ok);
    }

    // ---- Build output (same as v258) ----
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
    fprintf(stderr,"v269 output: nv=%d nf=%d score=%.2f\n",(int)ovx.size(),(int)ofi.size(),score_est);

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
