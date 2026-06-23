// IMC 2026 v306 - 0621.md A: Patch-level planar interior vertex collapse
// Strategy: cluster faces into planar patches -> identify interior vertices ->
// collapse interior edges with plane-projected placement.
// FUNDAMENTALLY different from multi-round planar cleanup (v292):
//   - Global patch clustering FIRST (not local normal comparison)
//   - Only interior vertices (not boundary-adjacent)
//   - Plane projection placement (not midpoint)
//   - Single pass within each patch (not iterative global passes)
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

static void output_meshoptimizer(const float* vx,const float* vy,const float* vz,
                                 const int* fi,const int* fj,const int* fk,int nv,int nf){
    vector<float> positions((size_t)nv*3);
    vector<unsigned int> indices((size_t)nf*3);
    for(int i=0;i<nv;i++){positions[3*i]=vx[i];positions[3*i+1]=vy[i];positions[3*i+2]=vz[i];}
    for(int i=0;i<nf;i++){indices[3*i]=(unsigned)fi[i];indices[3*i+1]=(unsigned)fj[i];indices[3*i+2]=(unsigned)fk[i];}
    vector<unsigned int> simplified(indices.size());float error=0;
    vector<float> normals;
    size_t target_faces;float error_limit;
    if(nv<10000){target_faces=max<size_t>(4,(size_t)nf*7109375/1000000000);error_limit=0.015f;}
    else if(nv<30000){target_faces=max<size_t>(4,(size_t)nf*38375/100000);error_limit=0.005f;}
    else{target_faces=max<size_t>(4,(size_t)nf*174375/1000000);error_limit=0.006f;}
    size_t target=target_faces*3;size_t count;
    if(nv>100000){
        normals.assign((size_t)nv*3,0);
        for(int i=0;i<nf;i++){V3 a{vx[fi[i]],vy[fi[i]],vz[fi[i]]},b{vx[fj[i]],vy[fj[i]],vz[fj[i]]},c{vx[fk[i]],vy[fk[i]],vz[fk[i]]};V3 n=cross(b-a,c-a);float l=len(n);if(l<1e-20f)continue;n=n*(1.0f/l);for(int v:{fi[i],fj[i],fk[i]}){normals[3*v]+=n.x;normals[3*v+1]+=n.y;normals[3*v+2]+=n.z;}}
        for(int i=0;i<nv;i++){V3 n{normals[3*i],normals[3*i+1],normals[3*i+2]};float l=len(n);if(l>1e-20f){normals[3*i]/=l;normals[3*i+1]/=l;normals[3*i+2]/=l;}}
        float weights[3]={4,4,4};
        count=meshopt_simplifyWithAttributes(simplified.data(),indices.data(),indices.size(),positions.data(),(size_t)nv,3*sizeof(float),normals.data(),3*sizeof(float),weights,3,nullptr,target,error_limit,0,&error);
    }else count=meshopt_simplify(simplified.data(),indices.data(),indices.size(),positions.data(),(size_t)nv,3*sizeof(float),target,error_limit,0,&error);
    simplified.resize(count);
    vector<int> remap(nv,-1);vector<float> ox,oy,oz;
    for(unsigned int v:simplified)if(remap[v]<0){remap[v]=(int)ox.size();ox.push_back(positions[3*v]);oy.push_back(positions[3*v+1]);oz.push_back(positions[3*v+2]);}
    vector<int> ofi,ofj,ofk;unordered_set<uint64_t,KH> seen;
    for(size_t i=0;i+2<simplified.size();i+=3){int a=remap[simplified[i]],b=remap[simplified[i+1]],c=remap[simplified[i+2]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;int lo=min({a,b,c}),hi=max({a,b,c}),mid=a+b+c-lo-hi;uint64_t key=((uint64_t)lo<<40)|((uint64_t)mid<<20)|(uint64_t)hi;if(!seen.insert(key).second)continue;ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);}
    if(ox.size()<4||ofi.size()<4){ox.assign(vx,vx+nv);oy.assign(vy,vy+nv);oz.assign(vz,vz+nv);ofi.assign(fi,fi+nf);ofj.assign(fj,fj+nf);ofk.assign(fk,fk+nf);}
    fprintf(stderr,"hybrid qem: %dv/%df -> %dv/%df\n",nv,nf,(int)ox.size(),(int)ofi.size());
    string out;out.reserve(ox.size()*40+ofi.size()*24+32);char line[96];
    int n=snprintf(line,sizeof line,"%d %d\n",(int)ox.size(),(int)ofi.size());out.append(line,n);
    for(int i=0;i<(int)ox.size();i++){n=snprintf(line,sizeof line,"v %.10g %.10g %.10g\n",ox[i],oy[i],oz[i]);out.append(line,n);}
    for(int i=0;i<(int)ofi.size();i++){n=snprintf(line,sizeof line,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(line,n);}
    fwrite(out.data(),1,out.size(),stdout);
}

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
    float haus_ratio=0.050f;int target_nv=max(100,nv/20);
    if(nv>=10000 && nv<=100000){haus_ratio=0.020f;target_nv=max(100,(int)ceilf(0.50f*nv));}
    float haus_limit2=(haus_ratio*diag)*(haus_ratio*diag);
    fprintf(stderr,"v306 patch-interior: nv=%d nf=%d diag=%.3f target=%d\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    vector<Q> quad(nv);
    for(int i=0;i<nf;i++){V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};V3 n=cross(p1-p0,p2-p0);float area2=len2(n);if(area2<1e-30f)continue;float il=1.0f/sqrtf(area2);Q q(n.x*il,n.y*il,n.z*il,-dot({n.x*il,n.y*il,n.z*il},p0));quad[fi[i]]=quad[fi[i]]+q;quad[fj[i]]=quad[fj[i]]+q;quad[fk[i]]=quad[fk[i]]+q;}

    vector<int> parent(nv);vector<float> max_d2(nv,0);vector<V3> rep_pos(nv);
    for(int i=0;i<nv;i++){parent[i]=i;rep_pos[i]={vx[i],vy[i],vz[i]};}
    function<int(int)> uf_find=[&](int x){while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}return x;};
    auto uf_unite=[&](int a,int b,float nd2,V3 rpos){a=uf_find(a);b=uf_find(b);if(a==b)return;if(a<b)swap(a,b);parent[a]=b;max_d2[b]=nd2;rep_pos[b]=rpos;};

    struct Edge{float cost;int a;int b;};
    vector<Edge> edges;unordered_set<uint64_t,KH> edge_set;
    for(int i=0;i<nf;i++){for(int k=0;k<3;k++){int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}if(a>b)swap(a,b);uint64_t key=((uint64_t)(uint32_t)a<<32)|b;if(edge_set.count(key))continue;edge_set.insert(key);edges.push_back({len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});}}
    sort(edges.begin(),edges.end(),[](const Edge&x,const Edge&y){return x.cost<y.cost;});

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;const int MAX_STALE=200000;int ei=0,stale=0;
    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>MAX_STALE)break;continue;}
        int ra=uf_find(e.a),rb=uf_find(e.b);if(ra==rb)continue;
        unordered_set<int> na,nb;
        for(int fid:vf[e.a])if(f_alive[fid]){if(fi[fid]==e.a){na.insert(fj[fid]);na.insert(fk[fid]);}else if(fj[fid]==e.a){na.insert(fi[fid]);na.insert(fk[fid]);}else{na.insert(fi[fid]);na.insert(fj[fid]);}}
        for(int fid:vf[e.b])if(f_alive[fid]){if(fi[fid]==e.b){nb.insert(fj[fid]);nb.insert(fk[fid]);}else if(fj[fid]==e.b){nb.insert(fi[fid]);nb.insert(fk[fid]);}else{nb.insert(fi[fid]);nb.insert(fj[fid]);}}
        na.erase(e.a);na.erase(e.b);nb.erase(e.a);nb.erase(e.b);
        vector<int> common;for(int v:na)if(nb.count(v))common.push_back(v);
        if(common.size()!=2)continue;
        V3 rA=rep_pos[ra],rB=rep_pos[rb];float dA2=max_d2[ra],dB2=max_d2[rb];float dA=sqrtf(dA2),dB=sqrtf(dB2);
        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};float L2=len2(dir);if(L2<1e-20f){stale++;continue;}float L=sqrtf(L2);
        float t_opt=(dB-dA+L)/(2.0f*L);if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
        V3 new_pos={rA.x+t_opt*(rB.x-rA.x),rA.y+t_opt*(rB.y-rA.y),rA.z+t_opt*(rB.z-rA.z)};
        float ndA=dA+t_opt*L,ndB=dB+(1.0f-t_opt)*L,nd2=max(ndA*ndA,ndB*ndB);
        if(nd2>haus_limit2){stale++;continue;}
        int keep=e.a,rem=e.b;v_alive[rem]=0;vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;quad[keep]=quad[keep]+quad[rem];
        int dead=0;for(int fid:vf[rem]){if(!f_alive[fid])continue;int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;dead++;}else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}}}
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
        vector<int> clean;for(int fid:vf[keep])if(f_alive[fid]){V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}else clean.push_back(fid);}
        vf[keep].swap(clean);uf_unite(keep,rem,nd2,new_pos);cur_nv--;stale=0;
    }
    fprintf(stderr,"v306: after EC nv=%d\n",cur_nv);

    // ---- v278 planar cleanup (keep existing safe cleanup) ----
    {float planar_dot=(nv>100000)?0.997f:0.998f;vector<Edge> pe;unordered_set<uint64_t,KH> ps;
    for(int i=0;i<nf;i++)if(f_alive[i]){int vv[3]={fi[i],fj[i],fk[i]};for(int k=0;k<3;k++){int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);uint64_t key=((uint64_t)(uint32_t)a<<32)|b;if(ps.insert(key).second)pe.push_back({len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});}}
    sort(pe.begin(),pe.end(),[](const Edge&x,const Edge&y){return x.cost<y.cost;});int pok=0;
    for(const Edge&e:pe){int a=e.a,b=e.b;if(!v_alive[a]||!v_alive[b])continue;int incident=0;for(int id:vf[a])if(f_alive[id]){if(fi[id]==b||fj[id]==b||fk[id]==b)incident++;}if(incident<2)continue;
    unordered_set<int> na,nb;for(int id:vf[a])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)na.insert(z);}for(int id:vf[b])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)nb.insert(z);}int common=0;for(int z:na)if(nb.count(z))common++;if(common!=2)continue;
    V3 ref{0,0,0};bool have=false,flat=true;auto ck=[&](int id){if(!f_alive[id]||!flat)return;V3 p{vx[fi[id]],vy[fi[id]],vz[fi[id]]},q{vx[fj[id]],vy[fj[id]],vz[fj[id]]},r{vx[fk[id]],vy[fk[id]],vz[fk[id]]};V3 n=cross(q-p,r-p);float l=len(n);if(l<1e-20f){flat=false;return;}n=n*(1.0f/l);if(!have){ref=n;have=true;}else if(dot(ref,n)<planar_dot)flat=false;};
    for(int id:vf[a])ck(id);for(int id:vf[b])ck(id);if(!flat||!have)continue;
    V3 np{0.5f*(vx[a]+vx[b]),0.5f*(vy[a]+vy[b]),0.5f*(vz[a]+vz[b])};int keep=a,rem=b;v_alive[rem]=0;vx[keep]=np.x;vy[keep]=np.y;vz[keep]=np.z;
    for(int id:vf[rem])if(f_alive[id]){if(fi[id]==rem)fi[id]=keep;if(fj[id]==rem)fj[id]=keep;if(fk[id]==rem)fk[id]=keep;if(fi[id]==fj[id]||fj[id]==fk[id]||fi[id]==fk[id])f_alive[id]=0;}
    for(int id:vf[rem])if(f_alive[id])vf[keep].push_back(id);vector<int> cl;for(int id:vf[keep])if(f_alive[id])cl.push_back(id);vf[keep].swap(cl);pok++;}
    fprintf(stderr,"v306 planar: %d dot=%.4f\n",pok,planar_dot);}

    // ---- NEW: Patch-level planar interior edge collapse (0621.md A) ----
    {
        // Step 1: Compute face normals for alive faces
        vector<V3> fnorm(nf,{0,0,0});
        vector<float> farea(nf,0);
        vector<V3> fcent(nf,{0,0,0});
        for(int i=0;i<nf;i++)if(f_alive[i]){
            V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
            V3 n=cross(p1-p0,p2-p0);float l=len(n);if(l<1e-20f)continue;
            fnorm[i]={n.x/l,n.y/l,n.z/l};farea[i]=0.5f*l;
            fcent[i]={(p0.x+p1.x+p2.x)/3,(p0.y+p1.y+p2.y)/3,(p0.z+p1.z+p2.z)/3};
        }

        // Step 2: Build face adjacency
        unordered_map<uint64_t,vector<int>> e2f;
        for(int i=0;i<nf;i++)if(f_alive[i]){
            int vv[3]={fi[i],fj[i],fk[i]};
            for(int k=0;k<3;k++){int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);e2f[((uint64_t)(uint32_t)a<<32)|b].push_back(i);}
        }
        vector<vector<int>> fadj(nf);
        for(auto&kv:e2f){auto&fl=kv.second;for(size_t ii=0;ii<fl.size();ii++)for(size_t jj=ii+1;jj<fl.size();jj++){fadj[fl[ii]].push_back(fl[jj]);fadj[fl[jj]].push_back(fl[ii]);}}

        // Step 3: Cluster faces into planar patches (BFS, dot >= 0.9992)
        float patch_dot=0.9992f;
        vector<int> patch_id(nf,-1);
        vector<vector<int>> patches;
        for(int seed=0;seed<nf;seed++)if(f_alive[seed] && patch_id[seed]<0 && len2(fnorm[seed])>1e-20f){
            vector<int> q;q.push_back(seed);patch_id[seed]=(int)patches.size();vector<int> pf;
            while(!q.empty()){int fid=q.back();q.pop_back();pf.push_back(fid);
                for(int nid:fadj[fid])if(f_alive[nid] && patch_id[nid]<0 && len2(fnorm[nid])>1e-20f && dot(fnorm[fid],fnorm[nid])>=patch_dot){patch_id[nid]=patch_id[seed];q.push_back(nid);}
            }
            patches.push_back(pf);
        }
        fprintf(stderr,"v306 patches: %d total, ",(int)patches.size());

        // Step 4: For each large patch, classify vertices and collapse interior edges
        int patch_interior_collapses=0;
        int patches_processed=0;
        for(size_t pi=0;pi<patches.size();pi++){
            auto&pf=patches[pi];
            if((int)pf.size()<30)continue; // Skip small patches (per 0621.md: min 20-50 faces)
            patches_processed++;

            // Compute patch plane (average normal, centroid)
            V3 pavg{0,0,0};float parea_tot=0;V3 pcent{0,0,0};
            for(int fid:pf){pavg=pavg+fnorm[fid]*farea[fid];parea_tot+=farea[fid];pcent=pcent+fcent[fid]*farea[fid];}
            if(parea_tot<1e-20f)continue;
            pavg={pavg.x/parea_tot,pavg.y/parea_tot,pavg.z/parea_tot};
            float pl=len(pavg);if(pl<1e-20f)continue;
            pavg={pavg.x/pl,pavg.y/pl,pavg.z/pl};
            pcent={pcent.x/parea_tot,pcent.y/parea_tot,pcent.z/parea_tot};

            // Classify vertices
            unordered_set<int> patch_verts,patch_boundary,patch_interior;
            unordered_map<uint64_t,int> edge_in_patch_count; // how many patch faces share this edge
            for(int fid:pf){
                int vv[3]={fi[fid],fj[fid],fk[fid]};
                patch_verts.insert(vv[0]);patch_verts.insert(vv[1]);patch_verts.insert(vv[2]);
                for(int k=0;k<3;k++){int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);edge_in_patch_count[((uint64_t)(uint32_t)a<<32)|b]++;}
            }
            // Boundary vertices: incident to edge with only 1 patch face
            for(auto&kv:edge_in_patch_count){
                if(kv.second<2){int a=(int)(uint32_t)(kv.first>>32),b=(int)(uint32_t)(kv.first&0xFFFFFFFF);patch_boundary.insert(a);patch_boundary.insert(b);}
            }
            for(int v:patch_verts){
                if(!patch_boundary.count(v)){
                    // Check: ALL incident faces belong to this patch
                    bool all_in=true;
                    for(int fid:vf[v])if(f_alive[fid] && patch_id[fid]!=(int)pi){all_in=false;break;}
                    if(all_in)patch_interior.insert(v);
                }
            }

            if((int)patch_interior.size()<3)continue;

            // Step 5: Build interior edges and collapse
            vector<Edge> iedges;
            unordered_set<uint64_t,KH> iedge_set;
            for(int v:patch_interior){
                for(int fid:vf[v])if(f_alive[fid] && patch_id[fid]==(int)pi){
                    int vv[3]={fi[fid],fj[fid],fk[fid]};
                    for(int k=0;k<3;k++){
                        int a=vv[k],b=vv[(k+1)%3];
                        if(!patch_interior.count(a)||!patch_interior.count(b))continue;
                        if(a>b)swap(a,b);
                        uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
                        if(iedge_set.count(key))continue;
                        iedge_set.insert(key);
                        V3 va{vx[a],vy[a],vz[a]},vb{vx[b],vy[b],vz[b]};
                        iedges.push_back({len2({vb.x-va.x,vb.y-va.y,vb.z-va.z}),a,b});
                    }
                }
            }
            sort(iedges.begin(),iedges.end(),[](const Edge&x,const Edge&y){return x.cost<y.cost;});

            // Collapse interior edges with plane projection
            for(const Edge&e:iedges){
                int a=e.a,b=e.b;
                if(!v_alive[a]||!v_alive[b])continue;
                if(!patch_interior.count(a)||!patch_interior.count(b))continue; // may have become boundary

                // Link condition
                unordered_set<int> na,nb;
                for(int fid:vf[a])if(f_alive[fid]){if(fi[fid]==a){na.insert(fj[fid]);na.insert(fk[fid]);}else if(fj[fid]==a){na.insert(fi[fid]);na.insert(fk[fid]);}else{na.insert(fi[fid]);na.insert(fj[fid]);}}
                for(int fid:vf[b])if(f_alive[fid]){if(fi[fid]==b){nb.insert(fj[fid]);nb.insert(fk[fid]);}else if(fj[fid]==b){nb.insert(fi[fid]);nb.insert(fk[fid]);}else{nb.insert(fi[fid]);nb.insert(fj[fid]);}}
                na.erase(a);na.erase(b);nb.erase(a);nb.erase(b);
                vector<int> common;for(int v:na)if(nb.count(v))common.push_back(v);
                if(common.size()!=2)continue;

                // Plane-projected placement: project midpoint to patch plane
                V3 mid={0.5f*(vx[a]+vx[b]),0.5f*(vy[a]+vy[b]),0.5f*(vz[a]+vz[b])};
                float dist=dot({mid.x-pcent.x,mid.y-pcent.y,mid.z-pcent.z},pavg);
                V3 np={mid.x-dist*pavg.x,mid.y-dist*pavg.y,mid.z-dist*pavg.z};

                // Check projection didn't move too far (safety: < 0.5% of bbox diag)
                float move2=len2({np.x-mid.x,np.y-mid.y,np.z-mid.z});
                if(move2>1e-6f*diag*diag)continue;

                // Check collapse keeps faces valid
                int keep=a,rem=b;v_alive[rem]=0;vx[keep]=np.x;vy[keep]=np.y;vz[keep]=np.z;
                bool valid=true;
                for(int fid:vf[rem])if(f_alive[fid]){
                    int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
                    if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;
                    if(fa==fb||fb==fc||fa==fc){valid=false;break;}
                    V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};
                    if(len2(cross(p1-p0,p2-p0))<1e-25f){valid=false;break;}
                    // Check new face normal still consistent with patch
                    if(len2(fnorm[fid])>1e-20f){V3 nn=cross(p1-p0,p2-p0);float nl=len(nn);if(nl>1e-20f){nn={nn.x/nl,nn.y/nl,nn.z/nl};if(dot(nn,pavg)<0.998f){valid=false;break;}}}
                }
                if(!valid){v_alive[rem]=1;continue;}
                // Also check vf[keep] faces
                for(int fid:vf[keep])if(f_alive[fid]&&fid!=rem){
                    V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
                    if(len2(cross(p1-p0,p2-p0))<1e-25f){valid=false;break;}
                    if(len2(fnorm[fid])>1e-20f){V3 nn=cross(p1-p0,p2-p0);float nl=len(nn);if(nl>1e-20f){nn={nn.x/nl,nn.y/nl,nn.z/nl};if(dot(nn,pavg)<0.998f){valid=false;break;}}}
                }
                if(!valid){v_alive[rem]=1;continue;}

                for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
                vector<int> clean;for(int fid:vf[keep])if(f_alive[fid])clean.push_back(fid);vf[keep].swap(clean);
                patch_interior_collapses++;
                // Update patch_interior: rem is dead, keep may now be boundary
                patch_interior.erase(rem);
            }
        }

        fprintf(stderr,"v306 patch-interior: %d patches (>30 faces), %d collapses\n",
            patches_processed,patch_interior_collapses);
    }

    // ---- Build output ----
    vector<int> remap(nv,-1);vector<float> ovx,ovy,ovz;
    for(int i=0;i<nv;i++)if(v_alive[i]){remap[i]=(int)ovx.size();ovx.push_back(vx[i]);ovy.push_back(vy[i]);ovz.push_back(vz[i]);}
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++)if(f_alive[i]){int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;V3 p0{ovx[a],ovy[a],ovz[a]},p1{ovx[b],ovy[b],ovz[b]},p2{ovx[c],ovy[c],ovz[c]};if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);}
    unordered_set<uint64_t,KH> seen;vector<int> dfi,dfj,dfk;
    for(int i=0;i<(int)ofi.size();i++){int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]});int md=ofi[i]+ofj[i]+ofk[i]-mn-mx;uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;if(!seen.count(key)){seen.insert(key);dfi.push_back(ofi[i]);dfj.push_back(ofj[i]);dfk.push_back(ofk[i]);}}
    ofi.swap(dfi);ofj.swap(dfj);ofk.swap(dfk);
    vector<char> used(ovx.size(),0);for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> remap2(ovx.size(),-1);vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap2[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)ofi.size();i++){int a=remap2[ofi[i]],b=remap2[ofj[i]],c=remap2[ofk[i]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    float score_est=100.0f*(1.0f-(float)ovx.size()/(float)nv);
    fprintf(stderr,"v306 output: nv=%d nf=%d score=%.2f\n",(int)ovx.size(),(int)ofi.size(),score_est);
    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);return 0;
}
