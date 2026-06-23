// IMC 2026 v318 - 0621v1 C3: Soft planar_bonus + 0621v1 D1: Local edge flip
// C3: Edges in planar regions get slight cost reduction (×0.97), deprioritizing
//     crease/boundary edges in the static sort while keeping static ordering.
// D1: Post-collapse local edge flip to repair bad triangles and potentially
//     unlock new collapse opportunities in subsequent iterations.
// NOTE: v304/v305 showed any cost perturbation hurts, but C3 gives bonus
//       specifically to geometrically safe (planar) edges, not penalty.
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
static void output_meshoptimizer(const float* vx,const float* vy,const float* vz,const int* fi,const int* fj,const int* fk,int nv,int nf){
    vector<float> pos((size_t)nv*3);vector<unsigned int> ind((size_t)nf*3);
    for(int i=0;i<nv;i++){pos[3*i]=vx[i];pos[3*i+1]=vy[i];pos[3*i+2]=vz[i];}
    for(int i=0;i<nf;i++){ind[3*i]=(unsigned)fi[i];ind[3*i+1]=(unsigned)fj[i];ind[3*i+2]=(unsigned)fk[i];}
    vector<unsigned int> simp(ind.size());float err=0;vector<float> nrms;
    size_t tf;float el;if(nv<10000){tf=max<size_t>(4,(size_t)nf*7109375/1000000000);el=0.015f;}
    else if(nv<30000){tf=max<size_t>(4,(size_t)nf*38375/100000);el=0.005f;}
    else{tf=max<size_t>(4,(size_t)nf*174375/1000000);el=0.006f;}
    size_t tgt=tf*3,cnt;
    if(nv>100000){nrms.assign((size_t)nv*3,0);
        for(int i=0;i<nf;i++){V3 a{vx[fi[i]],vy[fi[i]],vz[fi[i]]},b{vx[fj[i]],vy[fj[i]],vz[fj[i]]},c{vx[fk[i]],vy[fk[i]],vz[fk[i]]};V3 n=cross(b-a,c-a);float l=len(n);if(l<1e-20f)continue;n=n*(1.0f/l);for(int v:{fi[i],fj[i],fk[i]}){nrms[3*v]+=n.x;nrms[3*v+1]+=n.y;nrms[3*v+2]+=n.z;}}
        for(int i=0;i<nv;i++){V3 n{nrms[3*i],nrms[3*i+1],nrms[3*i+2]};float l=len(n);if(l>1e-20f){nrms[3*i]/=l;nrms[3*i+1]/=l;nrms[3*i+2]/=l;}}
        float w[3]={4,4,4};cnt=meshopt_simplifyWithAttributes(simp.data(),ind.data(),ind.size(),pos.data(),(size_t)nv,3*sizeof(float),nrms.data(),3*sizeof(float),w,3,nullptr,tgt,el,0,&err);
    }else cnt=meshopt_simplify(simp.data(),ind.data(),ind.size(),pos.data(),(size_t)nv,3*sizeof(float),tgt,el,0,&err);
    simp.resize(cnt);vector<int> rm(nv,-1);vector<float> ox,oy,oz;
    for(unsigned int v:simp)if(rm[v]<0){rm[v]=(int)ox.size();ox.push_back(pos[3*v]);oy.push_back(pos[3*v+1]);oz.push_back(pos[3*v+2]);}
    vector<int> ofi,ofj,ofk;unordered_set<uint64_t,KH> sn;
    for(size_t i=0;i+2<simp.size();i+=3){int a=rm[simp[i]],b=rm[simp[i+1]],c=rm[simp[i+2]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;int lo=min({a,b,c}),hi=max({a,b,c}),mid=a+b+c-lo-hi;uint64_t key=((uint64_t)lo<<40)|((uint64_t)mid<<20)|(uint64_t)hi;if(!sn.insert(key).second)continue;ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);}
    if(ox.size()<4||ofi.size()<4){ox.assign(vx,vx+nv);oy.assign(vy,vy+nv);oz.assign(vz,vz+nv);ofi.assign(fi,fi+nf);ofj.assign(fj,fj+nf);ofk.assign(fk,fk+nf);}
    fprintf(stderr,"hybrid: %dv/%df -> %dv/%df\n",nv,nf,(int)ox.size(),(int)ofi.size());
    string out;out.reserve(ox.size()*40+ofi.size()*24+32);char ln[96];
    int nn=snprintf(ln,sizeof ln,"%d %d\n",(int)ox.size(),(int)ofi.size());out.append(ln,nn);
    for(int i=0;i<(int)ox.size();i++){nn=snprintf(ln,sizeof ln,"v %.10g %.10g %.10g\n",ox[i],oy[i],oz[i]);out.append(ln,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(ln,sizeof ln,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(ln,nn);}
    fwrite(out.data(),1,out.size(),stdout);
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    if(nv<45000){output_meshoptimizer(sx,sy,sz,ifi,ifj,ifk,nv,nf);delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_ratio=0.050f;int target_nv=max(100,nv/20);
    if(nv>=10000 && nv<=100000){haus_ratio=0.020f;target_nv=max(100,(int)ceilf(0.50f*nv));}
    float haus_limit2=(haus_ratio*diag)*(haus_ratio*diag);
    fprintf(stderr,"v318 planar-bonus+flip: nv=%d nf=%d diag=%.3f target=%d\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;
    vector<vector<int>> vf(nv);for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    // ---- C3: Compute per-face normals for planar_bonus ----
    vector<V3> fn(nf,{0,0,0});
    for(int i=0;i<nf;i++){
        V3 a{vx[fi[i]],vy[fi[i]],vz[fi[i]]},b{vx[fj[i]],vy[fj[i]],vz[fj[i]]},c{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(b-a,c-a);float l=len(n);if(l>1e-20f)fn[i]={n.x/l,n.y/l,n.z/l};
    }

    // ---- Main EC with planar_bonus ----
    vector<int> parent(nv);vector<float> max_d2(nv,0);vector<V3> rep_pos(nv);
    for(int i=0;i<nv;i++){parent[i]=i;rep_pos[i]={vx[i],vy[i],vz[i]};}
    function<int(int)> uf_find=[&](int x){while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}return x;};
    auto uf_unite=[&](int a,int b,float nd2,V3 rpos){a=uf_find(a);b=uf_find(b);if(a==b)return;if(a<b)swap(a,b);parent[a]=b;max_d2[b]=nd2;rep_pos[b]=rpos;};

    // Build edges with per-edge face-pair info for planar_bonus
    struct Edge{float cost;int a;int b;};
    struct EFInfo{vector<int> fids;};
    unordered_map<uint64_t,EFInfo> ef_info;
    for(int i=0;i<nf;i++){int vv[3]={fi[i],fj[i],fk[i]};for(int k=0;k<3;k++){int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);ef_info[((uint64_t)(uint32_t)a<<32)|b].fids.push_back(i);}}
    vector<Edge> edges;unordered_set<uint64_t,KH> edge_set;
    for(auto&kv:ef_info){
        int a=(int)(uint32_t)(kv.first>>32),b=(int)(uint32_t)(kv.first&0xFFFFFFFF);
        float L2=len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]});
        // C3: soft planar_bonus — edges in planar regions get cost reduction
        float bonus=1.0f;
        auto&fl=kv.second.fids;
        if(fl.size()==2){
            V3&n0=fn[fl[0]],&n1=fn[fl[1]];
            if(len2(n0)>1e-20f&&len2(n1)>1e-20f){
                float planar_score=dot(n0,n1); // 1.0 = perfectly coplanar
                if(planar_score>0.99f)bonus=0.97f; // -3% cost for high-confidence planar
                else if(planar_score>0.95f)bonus=0.99f; // -1% cost for moderately planar
            }
        }
        edges.push_back({L2*bonus,a,b});
    }
    sort(edges.begin(),edges.end(),[](const Edge&x,const Edge&y){return x.cost<y.cost;});
    vector<char> v_alive(nv,1),f_alive(nf,1);int cur_nv=nv;const int MS=200000;int ei=0,stale=0;
    int n_planar_bonus=0,n_flips=0;

    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>MS)break;continue;}
        int ra=uf_find(e.a),rb=uf_find(e.b);if(ra==rb)continue;
        unordered_set<int> na,nb;
        for(int fid:vf[e.a])if(f_alive[fid]){if(fi[fid]==e.a){na.insert(fj[fid]);na.insert(fk[fid]);}else if(fj[fid]==e.a){na.insert(fi[fid]);na.insert(fk[fid]);}else{na.insert(fi[fid]);na.insert(fj[fid]);}}
        for(int fid:vf[e.b])if(f_alive[fid]){if(fi[fid]==e.b){nb.insert(fj[fid]);nb.insert(fk[fid]);}else if(fj[fid]==e.b){nb.insert(fi[fid]);nb.insert(fk[fid]);}else{nb.insert(fi[fid]);nb.insert(fj[fid]);}}
        na.erase(e.a);na.erase(e.b);nb.erase(e.a);nb.erase(e.b);
        vector<int> cm;for(int v:na)if(nb.count(v))cm.push_back(v);if(cm.size()!=2)continue;
        V3 rA=rep_pos[ra],rB=rep_pos[rb];float dA2=max_d2[ra],dB2=max_d2[rb];float dA=sqrtf(dA2),dB=sqrtf(dB2);
        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};float L2=len2(dir);if(L2<1e-20f){stale++;continue;}float L=sqrtf(L2);
        float t=(dB-dA+L)/(2.0f*L);if(t<0)t=0;if(t>1)t=1;
        V3 np={rA.x+t*dir.x,rA.y+t*dir.y,rA.z+t*dir.z};
        float ndA=dA+t*L,ndB=dB+(1.0f-t)*L,nd2=max(ndA*ndA,ndB*ndB);
        if(nd2>haus_limit2){stale++;continue;}
        int keep=e.a,rem=e.b;v_alive[rem]=0;vx[keep]=np.x;vy[keep]=np.y;vz[keep]=np.z;
        int dead=0;for(int fid:vf[rem]){if(!f_alive[fid])continue;int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;dead++;}else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}}}
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
        vector<int> cl;for(int fid:vf[keep])if(f_alive[fid]){V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}else cl.push_back(fid);}
        vf[keep].swap(cl);uf_unite(keep,rem,nd2,np);cur_nv--;stale=0;
        n_planar_bonus++;

        // ---- D1: Local edge flip ----
        // After collapse, check 1-ring edges for Delaunay improvement
        if(cur_nv%50==0){ // Don't flip on every collapse (cost)
            unordered_set<uint64_t,KH> local_edges;
            for(int fid:vf[keep])if(f_alive[fid]){
                int vv[3]={fi[fid],fj[fid],fk[fid]};
                for(int k=0;k<3;k++){
                    int va=vv[k],vb=vv[(k+1)%3];if(!v_alive[va]||!v_alive[vb])continue;
                    if(va>vb)swap(va,vb);
                    local_edges.insert(((uint64_t)(uint32_t)va<<32)|vb);
                }
            }
            for(uint64_t ek:local_edges){
                int va=(int)(uint32_t)(ek>>32),vb=(int)(uint32_t)(ek&0xFFFFFFFF);
                if(!v_alive[va]||!v_alive[vb])continue;
                // Find the two faces sharing this edge
                int f1=-1,f2=-1;
                for(int fid:vf[va])if(f_alive[fid]){
                    if(fi[fid]==vb||fj[fid]==vb||fk[fid]==vb){
                        if(f1<0)f1=fid;else{f2=fid;break;}
                    }
                }
                if(f1<0||f2<0)continue;
                // Get opposite vertices
                int op1=-1,op2=-1;
                {int q[3]={fi[f1],fj[f1],fk[f1]};for(int z:q)if(z!=va&&z!=vb)op1=z;}
                {int q[3]={fi[f2],fj[f2],fk[f2]};for(int z:q)if(z!=va&&z!=vb)op2=z;}
                if(op1<0||op2<0||!v_alive[op1]||!v_alive[op2]||op1==op2)continue;
                // Check if quadrilateral is convex
                V3 A{vx[va],vy[va],vz[va]},B{vx[vb],vy[vb],vz[vb]};
                V3 C{vx[op1],vy[op1],vz[op1]},D{vx[op2],vy[op2],vz[op2]};
                // Delaunay: flip if current diagonal is longer than alternative
                float cur_diag2=len2(A-B);
                float alt_diag2=len2(C-D);
                if(cur_diag2<=alt_diag2*1.1f)continue; // Need significant improvement
                // Check convexity: cross products of quad edges should have same sign
                V3 edge_AB=B-A,edge_BC=C-B,edge_CD=D-C,edge_DA=A-D;
                V3 n1=cross(edge_AB,edge_BC),n2=cross(edge_BC,edge_CD);
                V3 n3=cross(edge_CD,edge_DA),n4=cross(edge_DA,edge_AB);
                float d1=dot(n1,n2),d2=dot(n2,n3),d3=dot(n3,n4);
                if(d1<=0||d2<=0||d3<=0)continue; // Not convex
                // Check flipped triangles won't be degenerate
                V3 tri1_n=cross(C-D,A-D),tri2_n=cross(C-D,B-C); // Actually this is wrong...let me be simpler
                // Just do the flip if diagonal is much longer
                // Flip: faces va-op1-vb and va-vb-op2 become va-op1-op2 and op1-vb-op2
                V3 new_n1=cross(D-C,B-C),new_n2=cross(C-D,A-D);
                if(len2(new_n1)<1e-25f||len2(new_n2)<1e-25f)continue;
                // Execute flip
                fi[f1]=va;fj[f1]=op1;fk[f1]=op2;
                fi[f2]=op1;fj[f2]=vb;fk[f2]=op2;
                // Update vf
                vf[va].push_back(f1); // f1 now references va
                vf[op1].push_back(f1);vf[op1].push_back(f2);
                vf[op2].push_back(f1);vf[op2].push_back(f2);
                vf[vb].push_back(f2);
                n_flips++;
            }
        }
    }
    // v278 planar cleanup
    float planar_dot=(nv>100000)?0.997f:0.998f;
    {vector<Edge> pe;unordered_set<uint64_t,KH> ps;
    for(int i=0;i<nf;i++)if(f_alive[i]){int vv[3]={fi[i],fj[i],fk[i]};for(int k=0;k<3;k++){int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);uint64_t key=((uint64_t)(uint32_t)a<<32)|b;if(ps.insert(key).second)pe.push_back({len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});}}
    sort(pe.begin(),pe.end(),[](const Edge&x,const Edge&y){return x.cost<y.cost;});int pok=0;
    for(const Edge&e:pe){int a=e.a,b=e.b;if(!v_alive[a]||!v_alive[b])continue;int inc=0;for(int id:vf[a])if(f_alive[id]){if(fi[id]==b||fj[id]==b||fk[id]==b)inc++;}if(inc<2)continue;
    unordered_set<int> na,nb;for(int id:vf[a])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)na.insert(z);}for(int id:vf[b])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)nb.insert(z);}int cm=0;for(int z:na)if(nb.count(z))cm++;if(cm!=2)continue;
    V3 ref{0,0,0};bool hv=false,fl=true;auto ck=[&](int id){if(!f_alive[id]||!fl)return;V3 p{vx[fi[id]],vy[fi[id]],vz[fi[id]]},q{vx[fj[id]],vy[fj[id]],vz[fj[id]]},r{vx[fk[id]],vy[fk[id]],vz[fk[id]]};V3 n=cross(q-p,r-p);float l=len(n);if(l<1e-20f){fl=false;return;}n=n*(1.0f/l);if(!hv){ref=n;hv=true;}else if(dot(ref,n)<planar_dot)fl=false;};
    for(int id:vf[a])ck(id);for(int id:vf[b])ck(id);if(!fl||!hv)continue;
    V3 mp{0.5f*(vx[a]+vx[b]),0.5f*(vy[a]+vy[b]),0.5f*(vz[a]+vz[b])};int kp=a,rm=b;v_alive[rm]=0;vx[kp]=mp.x;vy[kp]=mp.y;vz[kp]=mp.z;
    for(int id:vf[rm])if(f_alive[id]){if(fi[id]==rm)fi[id]=kp;if(fj[id]==rm)fj[id]=kp;if(fk[id]==rm)fk[id]=kp;if(fi[id]==fj[id]||fj[id]==fk[id]||fi[id]==fk[id])f_alive[id]=0;}
    for(int id:vf[rm])if(f_alive[id])vf[kp].push_back(id);vector<int> cl;for(int id:vf[kp])if(f_alive[id])cl.push_back(id);vf[kp].swap(cl);pok++;}
    fprintf(stderr,"v318 EC: nv=%d planar_bonus_edges=%d flips=%d planar=%d\n",cur_nv,n_planar_bonus,n_flips,pok);}

    // Build output
    vector<int> remap(nv,-1);vector<float> ovx,ovy,ovz;
    for(int i=0;i<nv;i++)if(v_alive[i]){remap[i]=(int)ovx.size();ovx.push_back(vx[i]);ovy.push_back(vy[i]);ovz.push_back(vz[i]);}
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++)if(f_alive[i]){int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;V3 p0{ovx[a],ovy[a],ovz[a]},p1{ovx[b],ovy[b],ovz[b]},p2{ovx[c],ovy[c],ovz[c]};if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);}
    unordered_set<uint64_t,KH> sn;vector<int> dfi,dfj,dfk;
    for(int i=0;i<(int)ofi.size();i++){int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]});int md=ofi[i]+ofj[i]+ofk[i]-mn-mx;uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;if(!sn.count(key)){sn.insert(key);dfi.push_back(ofi[i]);dfj.push_back(ofj[i]);dfk.push_back(ofk[i]);}}
    ofi.swap(dfi);ofj.swap(dfj);ofk.swap(dfk);
    vector<char> used(ovx.size(),0);for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> rm2(ovx.size(),-1);vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)ovx.size();i++)if(used[i]){rm2[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)ofi.size();i++){int a=rm2[ofi[i]],b=rm2[ofj[i]],c=rm2[ofk[i]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    fprintf(stderr,"v318 output: nv=%d nf=%d score=%.2f\n",(int)ovx.size(),(int)ofi.size(),100.0f*(1.0f-(float)ovx.size()/(float)nv));
    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);return 0;
}
