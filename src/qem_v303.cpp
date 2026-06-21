// IMC 2026 v303 - 0621.md Phase 1: Planar patch detection diagnostic
// Same simplification as v278, but runs planar patch analysis on the OUTPUT mesh.
// Reports: patch count, area distribution, interior vertex counts.
// Outputs the SAME mesh as v278 — this is a diagnostic tool.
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

// ---- v278 IDENTICAL SIMPLIFICATION (copy-pasted for self-containedness) ----
int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    if(nv<45000){
        // meshoptimizer path — same as v278
        vector<float> positions((size_t)nv*3);
        vector<unsigned int> indices((size_t)nf*3);
        for(int i=0;i<nv;i++){positions[3*i]=sx[i];positions[3*i+1]=sy[i];positions[3*i+2]=sz[i];}
        for(int i=0;i<nf;i++){indices[3*i]=(unsigned)ifi[i];indices[3*i+1]=(unsigned)ifj[i];indices[3*i+2]=(unsigned)ifk[i];}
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
                V3 a{sx[ifi[i]],sy[ifi[i]],sz[ifi[i]]},b{sx[ifj[i]],sy[ifj[i]],sz[ifj[i]]},c{sx[ifk[i]],sy[ifk[i]],sz[ifk[i]]};
                V3 n=cross(b-a,c-a);float l=len(n);if(l<1e-20f)continue;n=n*(1.0f/l);
                for(int v:{ifi[i],ifj[i],ifk[i]}){normals[3*v]+=n.x;normals[3*v+1]+=n.y;normals[3*v+2]+=n.z;}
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
        if(ox.size()<4||ofi.size()<4){ox.assign(sx,sx+nv);oy.assign(sy,sy+nv);oz.assign(sz,sz+nv);ofi.assign(ifi,ifi+nf);ofj.assign(ifj,ifj+nf);ofk.assign(ifk,ifk+nf);}
        delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;
        string out;out.reserve(ox.size()*40+ofi.size()*24+32);char line[96];
        int n=snprintf(line,sizeof line,"%d %d\n",(int)ox.size(),(int)ofi.size());out.append(line,n);
        for(int i=0;i<(int)ox.size();i++){n=snprintf(line,sizeof line,"v %.10g %.10g %.10g\n",ox[i],oy[i],oz[i]);out.append(line,n);}
        for(int i=0;i<(int)ofi.size();i++){n=snprintf(line,sizeof line,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(line,n);}
        fwrite(out.data(),1,out.size(),stdout);
        return 0;
    }

    // ---- EC path (identical to v278, but with added diagnostics) ----
    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_ratio=0.050f;
    int target_nv=max(100,nv/20);
    if(nv>=10000 && nv<=100000){haus_ratio=0.020f;target_nv=max(100,(int)ceilf(0.50f*nv));}
    float haus_limit2=(haus_ratio*diag)*(haus_ratio*diag);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    vector<Q> quad(nv);
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);float area2=len2(n);if(area2<1e-30f)continue;
        float il=1.0f/sqrtf(area2);
        Q q(n.x*il,n.y*il,n.z*il,-dot({n.x*il,n.y*il,n.z*il},p0));
        quad[fi[i]]=quad[fi[i]]+q;quad[fj[i]]=quad[fj[i]]+q;quad[fk[i]]=quad[fk[i]]+q;
    }

    vector<int> parent(nv);vector<float> max_d2(nv,0);vector<V3> rep_pos(nv);
    for(int i=0;i<nv;i++){parent[i]=i;rep_pos[i]={vx[i],vy[i],vz[i]};}
    function<int(int)> uf_find=[&](int x){while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}return x;};
    auto uf_unite=[&](int a,int b,float nd2,V3 rpos){a=uf_find(a);b=uf_find(b);if(a==b)return;if(a<b)swap(a,b);parent[a]=b;max_d2[b]=nd2;rep_pos[b]=rpos;};

    struct Edge{float cost;int a;int b;};
    vector<Edge> edges;unordered_set<uint64_t,KH> edge_set;
    for(int i=0;i<nf;i++){for(int k=0;k<3;k++){int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}if(a>b)swap(a,b);uint64_t key=((uint64_t)(uint32_t)a<<32)|b;if(edge_set.count(key))continue;edge_set.insert(key);V3 va{vx[a],vy[a],vz[a]},vb{vx[b],vy[b],vz[b]};edges.push_back({len2({vb.x-va.x,vb.y-va.y,vb.z-va.z}),a,b});}}
    sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;const int MAX_STALE=200000;int ei=0,stale=0;
    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>MAX_STALE)break;continue;}
        int ra=uf_find(e.a),rb=uf_find(e.b);if(ra==rb)continue;
        unordered_set<int> n_a,n_b;
        for(int fid:vf[e.a])if(f_alive[fid]){if(fi[fid]==e.a){n_a.insert(fj[fid]);n_a.insert(fk[fid]);}else if(fj[fid]==e.a){n_a.insert(fi[fid]);n_a.insert(fk[fid]);}else{n_a.insert(fi[fid]);n_a.insert(fj[fid]);}}
        for(int fid:vf[e.b])if(f_alive[fid]){if(fi[fid]==e.b){n_b.insert(fj[fid]);n_b.insert(fk[fid]);}else if(fj[fid]==e.b){n_b.insert(fi[fid]);n_b.insert(fk[fid]);}else{n_b.insert(fi[fid]);n_b.insert(fj[fid]);}}
        n_a.erase(e.a);n_a.erase(e.b);n_b.erase(e.a);n_b.erase(e.b);
        vector<int> common;for(int v:n_a)if(n_b.count(v))common.push_back(v);
        if(common.size()!=2)continue;
        V3 rA=rep_pos[ra],rB=rep_pos[rb];float dA2=max_d2[ra],dB2=max_d2[rb];float dA=sqrtf(dA2),dB=sqrtf(dB2);
        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};float L2=len2(dir);if(L2<1e-20f){stale++;continue;}float L=sqrtf(L2);
        float t_opt=(dB-dA+L)/(2.0f*L);if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
        V3 new_pos={rA.x+t_opt*(rB.x-rA.x),rA.y+t_opt*(rB.y-rA.y),rA.z+t_opt*(rB.z-rA.z)};
        float ndA=dA+t_opt*L,ndB=dB+(1.0f-t_opt)*L,nd2=max(ndA*ndA,ndB*ndB);
        if(nd2>haus_limit2){stale++;continue;}
        int keep=e.a,rem=e.b;v_alive[rem]=0;vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;quad[keep]=quad[keep]+quad[rem];
        int dead=0;
        for(int fid:vf[rem]){if(!f_alive[fid])continue;int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;dead++;}else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}}}
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
        vector<int> clean_vf;for(int fid:vf[keep])if(f_alive[fid]){V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}else{clean_vf.push_back(fid);}}
        vf[keep].swap(clean_vf);uf_unite(keep,rem,nd2,new_pos);cur_nv--;stale=0;
    }

    // Planar cleanup (same as v278)
    {float planar_dot=(nv>100000)?0.997f:0.998f;vector<Edge> planar_edges;unordered_set<uint64_t,KH> planar_seen;
    for(int i=0;i<nf;i++)if(f_alive[i]){int vv[3]={fi[i],fj[i],fk[i]};for(int k=0;k<3;k++){int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);uint64_t key=((uint64_t)(uint32_t)a<<32)|b;if(planar_seen.insert(key).second)planar_edges.push_back({len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});}}
    sort(planar_edges.begin(),planar_edges.end(),[](const Edge&x,const Edge&y){return x.cost<y.cost;});int planar_ok=0;
    for(const Edge&e:planar_edges){int a=e.a,b=e.b;if(!v_alive[a]||!v_alive[b])continue;int incident=0;for(int id:vf[a])if(f_alive[id]){if(fi[id]==b||fj[id]==b||fk[id]==b)incident++;}if(incident<2)continue;
    unordered_set<int> na,nb;for(int id:vf[a])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)na.insert(z);}for(int id:vf[b])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)nb.insert(z);}int common=0;for(int z:na)if(nb.count(z))common++;if(common!=2)continue;
    V3 ref{0,0,0};bool have=false,flat=true;auto check_face=[&](int id){if(!f_alive[id]||!flat)return;V3 p{vx[fi[id]],vy[fi[id]],vz[fi[id]]},q{vx[fj[id]],vy[fj[id]],vz[fj[id]]},r{vx[fk[id]],vy[fk[id]],vz[fk[id]]};V3 n=cross(q-p,r-p);float l=len(n);if(l<1e-20f){flat=false;return;}n=n*(1.0f/l);if(!have){ref=n;have=true;}else if(dot(ref,n)<planar_dot)flat=false;};
    for(int id:vf[a])check_face(id);for(int id:vf[b])check_face(id);if(!flat||!have)continue;
    V3 np{0.5f*(vx[a]+vx[b]),0.5f*(vy[a]+vy[b]),0.5f*(vz[a]+vz[b])};int keep=a,rem=b;v_alive[rem]=0;vx[keep]=np.x;vy[keep]=np.y;vz[keep]=np.z;
    for(int id:vf[rem])if(f_alive[id]){if(fi[id]==rem)fi[id]=keep;if(fj[id]==rem)fj[id]=keep;if(fk[id]==rem)fk[id]=keep;if(fi[id]==fj[id]||fj[id]==fk[id]||fi[id]==fk[id])f_alive[id]=0;}
    for(int id:vf[rem])if(f_alive[id])vf[keep].push_back(id);vector<int> clean;for(int id:vf[keep])if(f_alive[id])clean.push_back(id);vf[keep].swap(clean);planar_ok++;}
    fprintf(stderr,"v303 planar: %d dot=%.4f\n",planar_ok,planar_dot);}

    // ---- PLANAR PATCH DIAGNOSTIC (new in v303) ----
    // Build face adjacency and cluster by normal
    {
        // Face normals
        vector<V3> fnorm(nf,{0,0,0});
        vector<float> farea(nf,0);
        vector<V3> fcent(nf,{0,0,0});
        for(int i=0;i<nf;i++)if(f_alive[i]){
            V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
            V3 n=cross(p1-p0,p2-p0);float l=len(n);if(l<1e-20f)continue;
            fnorm[i]={n.x/l,n.y/l,n.z/l};
            farea[i]=0.5f*l;
            fcent[i]={(p0.x+p1.x+p2.x)/3,(p0.y+p1.y+p2.y)/3,(p0.z+p1.z+p2.z)/3};
        }
        // Build face adjacency (via edges)
        unordered_map<uint64_t,vector<int>> edge2faces;
        for(int i=0;i<nf;i++)if(f_alive[i]){
            int vv[3]={fi[i],fj[i],fk[i]};
            for(int k=0;k<3;k++){
                int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);
                uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
                edge2faces[key].push_back(i);
            }
        }
        vector<vector<int>> fadj(nf);
        for(auto&kv:edge2faces){
            auto&flist=kv.second;
            for(size_t ii=0;ii<flist.size();ii++)for(size_t jj=ii+1;jj<flist.size();jj++){
                fadj[flist[ii]].push_back(flist[jj]);
                fadj[flist[jj]].push_back(flist[ii]);
            }
        }

        // BFS clustering with planar_dot threshold
        vector<int> patch_id(nf,-1);
        vector<int> patch_sizes;
        vector<float> patch_areas;
        vector<int> patch_interior_count;
        float patch_dot = 0.999f; // Very conservative for diagnostic

        for(int seed=0;seed<nf;seed++)if(f_alive[seed] && patch_id[seed]<0 && len2(fnorm[seed])>1e-20f){
            vector<int> q;q.push_back(seed);patch_id[seed]=(int)patch_sizes.size();
            int psize=0;float parea=0;
            while(!q.empty()){
                int fid=q.back();q.pop_back();psize++;parea+=farea[fid];
                for(int nid:fadj[fid])if(f_alive[nid] && patch_id[nid]<0 && len2(fnorm[nid])>1e-20f){
                    if(dot(fnorm[fid],fnorm[nid])>=patch_dot){patch_id[nid]=patch_id[seed];q.push_back(nid);}
                }
            }
            patch_sizes.push_back(psize);
            patch_areas.push_back(parea);
        }

        // Count interior vertices per patch
        patch_interior_count.assign(patch_sizes.size(),0);
        vector<int> vert_patch_count(nv,0);
        vector<int> vert_primary_patch(nv,-1);
        for(int i=0;i<nf;i++)if(f_alive[i] && patch_id[i]>=0){
            int pid=patch_id[i];
            for(int v:{fi[i],fj[i],fk[i]}){
                if(vert_primary_patch[v]<0)vert_primary_patch[v]=pid;
                else if(vert_primary_patch[v]!=pid)vert_patch_count[v]++;
            }
        }
        // A vertex is "interior" to a patch if all its incident faces belong to that patch
        for(int i=0;i<nv;i++)if(v_alive[i] && vert_patch_count[i]==0 && vert_primary_patch[i]>=0){
            patch_interior_count[vert_primary_patch[i]]++;
        }

        // Report
        int large_patches=0,total_interior=0;float total_parea=0;
        for(size_t p=0;p<patch_sizes.size();p++)if(patch_sizes[p]>=20){
            large_patches++;
            total_interior+=patch_interior_count[p];
            total_parea+=patch_areas[p];
        }
        fprintf(stderr,"v303 diagnostic: %d patches (>=20 faces), total_interior_verts=%d, total_patch_area=%.2f (%.1f%% of bbox^2)\n",
            large_patches,total_interior,total_parea,100.0f*total_parea/(diag*diag));
        // Report top patches
        vector<pair<float,int>> ranked;
        for(size_t p=0;p<patch_sizes.size();p++)if(patch_sizes[p]>=20)ranked.push_back({(float)patch_sizes[p],(int)p});
        sort(ranked.begin(),ranked.end(),greater<pair<float,int>>());
        int topn=min(5,(int)ranked.size());
        for(int r=0;r<topn;r++){int p=ranked[r].second;
            fprintf(stderr,"  patch[%d]: faces=%d interior_v=%d area=%.4f\n",p,patch_sizes[p],patch_interior_count[p],patch_areas[p]);}
    }

    // ---- Build output (same as v278) ----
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
    fprintf(stderr,"v303 output: nv=%d nf=%d score=%.2f\n",(int)ovx.size(),(int)ofi.size(),score_est);
    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
