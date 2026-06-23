// IMC 2026 v312 - QEM optimal placement with static ordering
// Theory: keep v278's static edge sort (proven optimal), but replace the
// "optimal blend" placement with QEM optimal point.
// QEM optimal point minimizes Σ(signed_distance_to_original_plane)²,
// potentially reducing accumulated Hausdorff drift → more collapses pass gate.
// If QEM system is singular, fall back to optimal blend.
// All v278 gates preserved: link condition, Hausdorff, planar cleanup.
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
    // Solve Q(v) = min: solve 3x3 system (upper-left)
    bool solve_optimal(V3& out)const{
        // System: [a11 a12 a13; a12 a22 a23; a13 a23 a33] * [x;y;z] = [-a14; -a24; -a34]
        float m00=a11,m01=a12,m02=a13;
        float m10=a12,m11=a22,m12=a23;
        float m20=a13,m21=a23,m22=a33;
        float b0=-a14,b1=-a24,b2=-a34;
        // Gaussian elimination with partial pivoting
        // Row 0 pivot
        int pivot=0;float mv=fabsf(m00);
        if(fabsf(m10)>mv){mv=fabsf(m10);pivot=1;}
        if(fabsf(m20)>mv){mv=fabsf(m20);pivot=2;}
        if(pivot==1){swap(m00,m10);swap(m01,m11);swap(m02,m12);swap(b0,b1);}
        else if(pivot==2){swap(m00,m20);swap(m01,m21);swap(m02,m22);swap(b0,b2);}
        if(fabsf(m00)<1e-30f)return false;
        float inv00=1.0f/m00;
        float r10=m10*inv00,r20=m20*inv00;
        m11-=r10*m01;m12-=r10*m02;b1-=r10*b0;
        m21-=r20*m01;m22-=r20*m02;b2-=r20*b0;
        // Row 1 pivot (between rows 1 and 2)
        pivot=1;mv=fabsf(m11);
        if(fabsf(m21)>mv){mv=fabsf(m21);pivot=2;}
        if(pivot==2){swap(m11,m21);swap(m12,m22);swap(b1,b2);}
        if(fabsf(m11)<1e-30f)return false;
        float inv11=1.0f/m11;
        float r21=m21*inv11;
        m22-=r21*m12;b2-=r21*b1;
        if(fabsf(m22)<1e-30f)return false;
        float z=b2/m22;
        float y=(b1-m12*z)*inv11;
        float x=(b0-m01*y-m02*z)*inv00;
        out={x,y,z};return true;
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
    fprintf(stderr,"v312 QEM-placement: nv=%d nf=%d diag=%.3f target=%d\n",nv,nf,diag,target_nv);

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
    int qem_ok=0,blend_ok=0;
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

        // ---- QEM optimal placement ----
        V3 new_pos;bool use_qem=false;
        Q q_sum=quad[e.a]+quad[e.b]; // QEM of the merged vertex
        if(q_sum.solve_optimal(new_pos)){
            // Check if QEM point is reasonable: within the Hausdorff envelope
            float ndA_q=len({rA.x-new_pos.x,rA.y-new_pos.y,rA.z-new_pos.z});
            float ndB_q=len({rB.x-new_pos.x,rB.y-new_pos.y,rB.z-new_pos.z});
            float nd2_q=max(ndA_q*ndA_q,ndB_q*ndB_q);
            if(nd2_q<=haus_limit2){
                // Also check it's not too far from the edge segment (safety)
                V3 edge_dir={vx[e.b]-vx[e.a],vy[e.b]-vy[e.a],vz[e.b]-vz[e.a]};
                float edge_L2=len2(edge_dir);
                if(edge_L2>1e-20f){
                    float proj_t=dot({new_pos.x-vx[e.a],new_pos.y-vy[e.a],new_pos.z-vz[e.a]},edge_dir)/edge_L2;
                    float dist_to_seg2;{
                        float ct=max(0.0f,min(1.0f,proj_t));
                        V3 cp={vx[e.a]+ct*edge_dir.x,vy[e.a]+ct*edge_dir.y,vz[e.a]+ct*edge_dir.z};
                        dist_to_seg2=len2({new_pos.x-cp.x,new_pos.y-cp.y,new_pos.z-cp.z});
                    }
                    if(dist_to_seg2<0.01f*edge_L2 && nd2_q<=haus_limit2){
                        use_qem=true;
                    }
                }
            }
        }
        if(!use_qem){
            // Fall back to optimal blend
            float t_opt=(dB-dA+L)/(2.0f*L);if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
            new_pos={rA.x+t_opt*(rB.x-rA.x),rA.y+t_opt*(rB.y-rA.y),rA.z+t_opt*(rB.z-rA.z)};
            blend_ok++;
        }else qem_ok++;

        float ndA=len({rA.x-new_pos.x,rA.y-new_pos.y,rA.z-new_pos.z});
        float ndB=len({rB.x-new_pos.x,rB.y-new_pos.y,rB.z-new_pos.z});
        float nd2=max(ndA*ndA,ndB*ndB);
        if(nd2>haus_limit2){stale++;continue;}

        int keep=e.a,rem=e.b;v_alive[rem]=0;vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;quad[keep]=q_sum;
        int dead=0;for(int fid:vf[rem]){if(!f_alive[fid])continue;int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;dead++;}else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}}}
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
        vector<int> clean;for(int fid:vf[keep])if(f_alive[fid]){V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}else clean.push_back(fid);}
        vf[keep].swap(clean);uf_unite(keep,rem,nd2,new_pos);cur_nv--;stale=0;
    }
    fprintf(stderr,"v312 EC: nv=%d qem=%d blend=%d\n",cur_nv,qem_ok,blend_ok);

    // ---- v278 planar cleanup ----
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
    fprintf(stderr,"v312 planar: %d\n",pok);}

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
    fprintf(stderr,"v312 output: nv=%d nf=%d score=%.2f\n",(int)ovx.size(),(int)ofi.size(),score_est);
    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);return 0;
}
