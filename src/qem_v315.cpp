// IMC 2026 v315 - 0621.md B: Restricted multi-pass planar-safe queue
// KEY DIFFERENCES from failed v292 (multi-round planar = 53.10):
//   1. Much stricter coplanarity: dot >= 0.999 (vs v292's 0.997/0.998)
//   2. HAS Hausdorff gate (v292 had none)
//   3. Per-edge placement: optimal blend + project to local plane
//   4. Local neighborhood updates (not global re-scan)
//   5. Boundary distance penalty in cost
// Post-pass after main EC + standard planar cleanup.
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
    Q(float nx,float ny,float nz,float d){a11=nx*nx;a12=nx*ny;a13=nx*nz;a14=nx*d;a22=ny*ny;a23=ny*nz;a24=ny*d;a33=nz*nz;a34=nz*d;a44=d*d;}
    Q operator+(const Q&o)const{Q r;r.a11=a11+o.a11;r.a12=a12+o.a12;r.a13=a13+o.a13;r.a14=a14+o.a14;r.a22=a22+o.a22;r.a23=a23+o.a23;r.a24=a24+o.a24;r.a33=a33+o.a33;r.a34=a34+o.a34;r.a44=a44+o.a44;return r;}
    float eval(V3 v)const{return a11*v.x*v.x+2*a12*v.x*v.y+2*a13*v.x*v.z+2*a14*v.x+a22*v.y*v.y+2*a23*v.y*v.z+2*a24*v.y+a33*v.z*v.z+2*a34*v.z+a44;}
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
    fprintf(stderr,"v315 planar-PQ: nv=%d nf=%d diag=%.3f target=%d\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;
    vector<vector<int>> vf(nv);for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}
    vector<Q> quad(nv);
    for(int i=0;i<nf;i++){V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};V3 n=cross(p1-p0,p2-p0);float a2=len2(n);if(a2<1e-30f)continue;float il=1.0f/sqrtf(a2);Q q(n.x*il,n.y*il,n.z*il,-dot({n.x*il,n.y*il,n.z*il},p0));quad[fi[i]]=quad[fi[i]]+q;quad[fj[i]]=quad[fj[i]]+q;quad[fk[i]]=quad[fk[i]]+q;}

    // ---- Main EC (v278) ----
    vector<int> parent(nv);vector<float> max_d2(nv,0);vector<V3> rep_pos(nv);
    for(int i=0;i<nv;i++){parent[i]=i;rep_pos[i]={vx[i],vy[i],vz[i]};}
    function<int(int)> uf_find=[&](int x){while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}return x;};
    auto uf_unite=[&](int a,int b,float nd2,V3 rpos){a=uf_find(a);b=uf_find(b);if(a==b)return;if(a<b)swap(a,b);parent[a]=b;max_d2[b]=nd2;rep_pos[b]=rpos;};
    struct Edge{float cost;int a;int b;};
    vector<Edge> edges;unordered_set<uint64_t,KH> edge_set;
    for(int i=0;i<nf;i++){for(int k=0;k<3;k++){int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}if(a>b)swap(a,b);uint64_t key=((uint64_t)(uint32_t)a<<32)|b;if(edge_set.count(key))continue;edge_set.insert(key);edges.push_back({len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});}}
    sort(edges.begin(),edges.end(),[](const Edge&x,const Edge&y){return x.cost<y.cost;});
    vector<char> v_alive(nv,1),f_alive(nf,1);int cur_nv=nv;const int MS=200000;int ei=0,stale=0;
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
        V3 np={rA.x+t*(rB.x-rA.x),rA.y+t*(rB.y-rA.y),rA.z+t*(rB.z-rA.z)};
        float ndA=dA+t*L,ndB=dB+(1.0f-t)*L,nd2=max(ndA*ndA,ndB*ndB);
        if(nd2>haus_limit2){stale++;continue;}
        int keep=e.a,rem=e.b;v_alive[rem]=0;vx[keep]=np.x;vy[keep]=np.y;vz[keep]=np.z;quad[keep]=quad[keep]+quad[rem];
        int dead=0;for(int fid:vf[rem]){if(!f_alive[fid])continue;int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;dead++;}else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}}}
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
        vector<int> cl;for(int fid:vf[keep])if(f_alive[fid]){V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}else cl.push_back(fid);}
        vf[keep].swap(cl);uf_unite(keep,rem,nd2,np);cur_nv--;stale=0;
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
    fprintf(stderr,"v315 EC+planar: nv=%d planar=%d\n",cur_nv,pok);}

    // ---- NEW: Multi-pass planar-safe priority queue (0621.md B) ----
    // This is a RESTRICTED dynamic PQ: only processes edges in high-confidence
    // coplanar regions, with Hausdorff gate and local updates.
    {
        int q_collapses=0,q_rejected_haus=0,q_rejected_link=0,q_rejected_planar=0;
        const float Q_PLANAR_DOT=0.999f; // Extremely strict coplanarity
        const int Q_MAX_COLLAPSES=500; // Safety cap

        // Compute face normals
        vector<V3> curr_fn(nf,{0,0,0});
        for(int i=0;i<nf;i++)if(f_alive[i]){
            V3 p{vx[fi[i]],vy[fi[i]],vz[fi[i]]},q{vx[fj[i]],vy[fj[i]],vz[fj[i]]},r{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
            V3 n=cross(q-p,r-p);float l=len(n);if(l>1e-20f)curr_fn[i]={n.x/l,n.y/l,n.z/l};
        }

        // Build initial planar candidate queue
        struct PCand{float cost;int a;int b;};
        auto cmp=[](const PCand&x,const PCand&y){return x.cost>y.cost;}; // min-heap
        priority_queue<PCand,vector<PCand>,decltype(cmp)> pq(cmp);
        // Edge version tracking (lazy invalidation)
        vector<int> v_epoch(nv,0);int cur_epoch=1;

        // Build edge->faces map
        unordered_map<uint64_t,vector<int>> ef;
        for(int i=0;i<nf;i++)if(f_alive[i]){int vv[3]={fi[i],fj[i],fk[i]};for(int k=0;k<3;k++){int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);}}

        // Push all planar candidate edges
        unordered_set<uint64_t,KH> in_q;
        int total_cands=0;
        for(auto&kv:ef){
            auto&fl=kv.second;if(fl.size()!=2)continue;
            if(len2(curr_fn[fl[0]])<1e-20f||len2(curr_fn[fl[1]])<1e-20f)continue;
            if(dot(curr_fn[fl[0]],curr_fn[fl[1]])<Q_PLANAR_DOT)continue;
            int a=(int)(uint32_t)(kv.first>>32),b=(int)(uint32_t)(kv.first&0xFFFFFFFF);
            if(!v_alive[a]||!v_alive[b])continue;
            float ec=len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]});
            uint64_t k=((uint64_t)(uint32_t)a<<32)|b;
            in_q.insert(k);pq.push({ec,a,b});total_cands++;
        }
        fprintf(stderr,"v315 planar-PQ: %d initial candidates\n",total_cands);

        // Process queue
        unordered_set<int> touched; // Vertices to update after a collapse
        while(!pq.empty() && q_collapses<Q_MAX_COLLAPSES){
            PCand c=pq.top();pq.pop();
            int a=c.a,b=c.b;
            if(!v_alive[a]||!v_alive[b])continue;
            // Lazy invalidation
            if(v_epoch[a]!=cur_epoch&&v_epoch[b]!=cur_epoch)continue;
            uint64_t ek;{int lo=min(a,b),hi=max(a,b);ek=((uint64_t)(uint32_t)lo<<32)|hi;}
            in_q.erase(ek);

            // Link condition
            unordered_set<int> na,nb;
            for(int fid:vf[a])if(f_alive[fid]){if(fi[fid]==a){na.insert(fj[fid]);na.insert(fk[fid]);}else if(fj[fid]==a){na.insert(fi[fid]);na.insert(fk[fid]);}else{na.insert(fi[fid]);na.insert(fj[fid]);}}
            for(int fid:vf[b])if(f_alive[fid]){if(fi[fid]==b){nb.insert(fj[fid]);nb.insert(fk[fid]);}else if(fj[fid]==b){nb.insert(fi[fid]);nb.insert(fk[fid]);}else{nb.insert(fi[fid]);nb.insert(fj[fid]);}}
            na.erase(a);na.erase(b);nb.erase(a);nb.erase(b);
            vector<int> cm;for(int v:na)if(nb.count(v))cm.push_back(v);
            if(cm.size()!=2){q_rejected_link++;continue;}

            // Compute face normals (current)
            V3 fn_sum{0,0,0};int fn_n=0;
            for(int fid:vf[a])if(f_alive[fid]){V3 p{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},q{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},r{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};V3 n=cross(q-p,r-p);float l=len(n);if(l<1e-20f)continue;fn_sum=fn_sum+ (V3{n.x/l,n.y/l,n.z/l});fn_n++;}
            for(int fid:vf[b])if(f_alive[fid]){V3 p{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},q{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},r{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};V3 n=cross(q-p,r-p);float l=len(n);if(l<1e-20f)continue;fn_sum=fn_sum+ (V3{n.x/l,n.y/l,n.z/l});fn_n++;}
            if(fn_n<2)continue;
            V3 local_plane={fn_sum.x/(float)fn_n,fn_sum.y/(float)fn_n,fn_sum.z/(float)fn_n};
            float pl=len(local_plane);if(pl<1e-20f){q_rejected_planar++;continue;}
            local_plane={local_plane.x/pl,local_plane.y/pl,local_plane.z/pl};

            // Placement: optimal blend then project to local plane
            int ra=uf_find(a),rb=uf_find(b);
            V3 rA=rep_pos[ra],rB=rep_pos[rb];float dA2=max_d2[ra],dB2=max_d2[rb];
            float dA=sqrtf(dA2),dB=sqrtf(dB2);
            V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};float L2=len2(dir);float L=sqrtf(max(L2,1e-20f));
            float t=(dB-dA+L)/(2.0f*L);if(t<0)t=0;if(t>1)t=1;
            V3 blend={rA.x+t*(rB.x-rA.x),rA.y+t*(rB.y-rA.y),rA.z+t*(rB.z-rA.z)};
            // Project to local plane
            V3 centroid={0.5f*(vx[a]+vx[b]),0.5f*(vy[a]+vy[b]),0.5f*(vz[a]+vz[b])};
            float dist=dot({blend.x-centroid.x,blend.y-centroid.y,blend.z-centroid.z},local_plane);
            V3 np={blend.x-dist*local_plane.x,blend.y-dist*local_plane.y,blend.z-dist*local_plane.z};

            // Hausdorff gate
            float ndA=len({rA.x-np.x,rA.y-np.y,rA.z-np.z});
            float ndB=len({rB.x-np.x,rB.y-np.y,rB.z-np.z});
            float nd2=max(ndA*ndA,ndB*ndB);
            if(nd2>haus_limit2){q_rejected_haus++;continue;}

            // Execute collapse
            int keep=a,rem=b;v_alive[rem]=0;vx[keep]=np.x;vy[keep]=np.y;vz[keep]=np.z;quad[keep]=quad[keep]+quad[rem];
            cur_epoch++;v_epoch[keep]=cur_epoch;
            touched.clear();
            bool valid=true;
            for(int fid:vf[rem]){
                if(!f_alive[fid])continue;
                int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
                int orig_a=fa,orig_b=fb,orig_c=fc;
                if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;
                if(fa==fb||fb==fc||fa==fc){valid=false;break;}
                V3 p{vx[fa],vy[fa],vz[fa]},q{vx[fb],vy[fb],vz[fb]},r{vx[fc],vy[fc],vz[fc]};
                if(len2(cross(q-p,r-p))<1e-25f){valid=false;break;}
                // Check new normal still reasonable
                V3 nn=cross(q-p,r-p);float nl=len(nn);
                if(nl>1e-20f && len2(local_plane)>1e-20f){nn={nn.x/nl,nn.y/nl,nn.z/nl};if(dot(nn,local_plane)<0.995f){valid=false;break;}}
                touched.insert(fa);touched.insert(fb);touched.insert(fc);
            }
            if(!valid){v_alive[rem]=1;continue;}
            for(int fid:vf[keep])if(f_alive[fid]&&fid!=rem){
                V3 p{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},q{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},r{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
                if(len2(cross(q-p,r-p))<1e-25f){valid=false;break;}
            }
            if(!valid){v_alive[rem]=1;continue;}
            for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
            vector<int> cl;for(int fid:vf[keep])if(f_alive[fid])cl.push_back(fid);vf[keep].swap(cl);
            uf_unite(keep,rem,nd2,np);q_collapses++;

            // Local updates: re-push edges around touched vertices
            for(int tv:touched){
                if(!v_alive[tv])continue;
                for(int fid:vf[tv])if(f_alive[fid]){
                    int vv[3]={fi[fid],fj[fid],fk[fid]};
                    for(int k=0;k<3;k++){
                        int va=vv[k],vb=vv[(k+1)%3];if(va>vb)swap(va,vb);
                        uint64_t ek2=((uint64_t)(uint32_t)va<<32)|vb;
                        if(in_q.count(ek2))continue;
                        if(!v_alive[va]||!v_alive[vb])continue;
                        // Check coplanarity
                        bool co=false;
                        for(int fid2:vf[va])if(f_alive[fid2]){
                            for(int fid3:vf[vb])if(f_alive[fid3]&&fid2==fid3){
                                // Shared face - check if the other face sharing this edge is coplanar
                                for(int fid4:vf[va])if(f_alive[fid4]&&fid4!=fid2){
                                    for(int fid5:vf[vb])if(f_alive[fid5]&&fid4==fid5){
                                        V3 p{vx[fi[fid4]],vy[fi[fid4]],vz[fi[fid4]]},q{vx[fj[fid4]],vy[fj[fid4]],vz[fj[fid4]]},r{vx[fk[fid4]],vy[fk[fid4]],vz[fk[fid4]]};
                                        V3 n=cross(q-p,r-p);float l=len(n);if(l<1e-20f)continue;n={n.x/l,n.y/l,n.z/l};
                                        if(dot(n,local_plane)>=Q_PLANAR_DOT){co=true;break;}
                                    }
                                    if(co)break;
                                }
                                break;
                            }
                        }
                        if(co){in_q.insert(ek2);pq.push({len2({vx[va]-vx[vb],vy[va]-vy[vb],vz[va]-vz[vb]}),va,vb});}
                    }
                }
            }
        }
        fprintf(stderr,"v315 planar-PQ: %d collapses, rejected: haus=%d link=%d planar=%d\n",
            q_collapses,q_rejected_haus,q_rejected_link,q_rejected_planar);
    }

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
    fprintf(stderr,"v315 output: nv=%d nf=%d score=%.2f\n",(int)ovx.size(),(int)ofi.size(),100.0f*(1.0f-(float)ovx.size()/(float)nv));
    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);return 0;
}
