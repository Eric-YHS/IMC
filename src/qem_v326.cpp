// IMC 2026 v326 - v278 EC for large meshes, but for 45k-100k use binary search
// over the EC vertex target guided by a low-resolution 6-view SSIM proxy.
// The evaluator only reveals SSIM on full 1024^2 images; we render at 128^2 and
// compute the same FinalSSIM formula.  We binary-search the most aggressive
// target whose proxy FinalSSIM stays above 0.94, giving a safety margin for the
// official evaluator.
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

static void output_meshoptimizer(const float* vx,const float* vy,const float* vz,
                                 const int* fi,const int* fj,const int* fk,int nv,int nf){
    vector<float> positions((size_t)nv*3);
    vector<unsigned int> indices((size_t)nf*3);
    for(int i=0;i<nv;i++){positions[3*i]=vx[i];positions[3*i+1]=vy[i];positions[3*i+2]=vz[i];}
    for(int i=0;i<nf;i++){indices[3*i]=(unsigned)fi[i];indices[3*i+1]=(unsigned)fj[i];indices[3*i+2]=(unsigned)fk[i];}
    vector<unsigned int> simplified(indices.size());
    float error=0;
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
    size_t count=meshopt_simplify(simplified.data(),indices.data(),indices.size(),positions.data(),(size_t)nv,3*sizeof(float),target_faces*3,error_limit,0,&error);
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
    fprintf(stderr,"v326 meshopt: %dv/%df -> %dv/%df error=%.6f\n",nv,nf,(int)ox.size(),(int)ofi.size(),error);
    string out;out.reserve(ox.size()*40+ofi.size()*24+32);char line[96];
    int n=snprintf(line,sizeof line,"%d %d\n",(int)ox.size(),(int)ofi.size());out.append(line,n);
    for(int i=0;i<(int)ox.size();i++){n=snprintf(line,sizeof line,"v %.10g %.10g %.10g\n",ox[i],oy[i],oz[i]);out.append(line,n);}
    for(int i=0;i<(int)ofi.size();i++){n=snprintf(line,sizeof line,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(line,n);}
    fwrite(out.data(),1,out.size(),stdout);
}

// ---------------------------------------------------------------------------
// 6-view low-res renderer + SSIM
// ---------------------------------------------------------------------------
struct ViewImage{
    vector<float> depth;    // 0..255
    vector<float> nx,ny,nz; // -1..1
    vector<char> fg;       // 1 = foreground
};

static inline V3 norm(V3 a){float l=len(a);return l>1e-20f?a*(1.0f/l):V3{0,0,0};}

static void cam_basis(int view,V3& axis,V3& right,V3& up){
    static const V3 dirs[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    axis=dirs[view];V3 fwd=axis*(-1.0f);
    V3 guide=fabsf(fwd.y)<0.99f?V3{0,1,0}:V3{0,0,1};
    right=norm(cross(fwd,guide));up=cross(right,fwd);
}

static inline float cross2(float ax,float ay,float bx,float by,float cx,float cy){
    return (bx-ax)*(cy-ay)-(by-ay)*(cx-ax);
}

static ViewImage render_view(const vector<float>& vx,const vector<float>& vy,const vector<float>& vz,
                             const vector<int>& fi,const vector<int>& fj,const vector<int>& fk,
                             int view,int res){
    ViewImage out;
    int N=res*res;
    out.depth.assign(N,255.0f);
    out.nx.assign(N,0);out.ny.assign(N,0);out.nz.assign(N,0);
    out.fg.assign(N,0);

    V3 axis,right,up;cam_basis(view,axis,right,up);
    float focal=800.0f*res/1024.0f;
    float c=0.5f*res;

    struct P{float x,y,z;};
    int nv=(int)vx.size(),nf=(int)fi.size();
    vector<P> q(nv);
    for(int i=0;i<nv;i++){
        V3 d{vx[i]-axis.x*2.5f,vy[i]-axis.y*2.5f,vz[i]-axis.z*2.5f};
        float z=dot(d,axis*(-1.0f));z=max(z,1e-5f);
        q[i]={focal*dot(d,right)/z+c,focal*dot(d,up)/z+c,z};
    }

    for(int i=0;i<nf;i++){
        P a=q[fi[i]],b=q[fj[i]],c=q[fk[i]];
        if(a.z<=0||b.z<=0||c.z<=0)continue;
        float area=cross2(a.x,a.y,b.x,b.y,c.x,c.y);
        if(fabsf(area)<1e-10f)continue;
        int x0=max(0,(int)floorf(min(a.x,min(b.x,c.x))));
        int x1=min(res-1,(int)ceilf(max(a.x,max(b.x,c.x))));
        int y0=max(0,(int)floorf(min(a.y,min(b.y,c.y))));
        int y1=min(res-1,(int)ceilf(max(a.y,max(b.y,c.y))));
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=norm(cross(p1-p0,p2-p0));
        for(int y=y0;y<=y1;y++){
            for(int x=x0;x<=x1;x++){
                float px=x+0.5f,py=y+0.5f;
                float w0=cross2(b.x,b.y,c.x,c.y,px,py)/area;
                float w1=cross2(c.x,c.y,a.x,a.y,px,py)/area;
                float w2=1.0f-w0-w1;
                if(w0<-1e-5f||w1<-1e-5f||w2<-1e-5f)continue;
                float inv=w0/a.z+w1/b.z+w2/c.z;
                if(inv<=1e-10f)continue;
                float z=1.0f/inv;
                int idx=y*res+x;
                if(z<out.depth[idx]){
                    out.depth[idx]=z;
                    out.fg[idx]=1;
                    out.nx[idx]=n.x;out.ny[idx]=n.y;out.nz[idx]=n.z;
                }
            }
        }
    }
    return out;
}

static float ssim_channel(const float* A,const float* B,const vector<char>& fg,int res){
    const int W=11;
    const float C1=(0.01f*255)*(0.01f*255);
    const float C2=(0.03f*255)*(0.03f*255);
    double ssim=0;int windows=0;
    int half=W/2;
    for(int y=half;y<res-half;y++){
        for(int x=half;x<res-half;x++){
            int c=y*res+x;
            if(!fg[c])continue;
            double mu1=0,mu2=0;
            for(int dy=-half;dy<=half;dy++){
                for(int dx=-half;dx<=half;dx++){
                    int i=(y+dy)*res+(x+dx);
                    mu1+=A[i];mu2+=B[i];
                }
            }
            mu1/=(W*W);mu2/=(W*W);
            double s1=0,s2=0,cov=0;
            for(int dy=-half;dy<=half;dy++){
                for(int dx=-half;dx<=half;dx++){
                    int i=(y+dy)*res+(x+dx);
                    double a=A[i]-mu1,bv=B[i]-mu2;
                    s1+=a*a;s2+=bv*bv;cov+=a*bv;
                }
            }
            s1/=(W*W-1);s2/=(W*W-1);cov/=(W*W-1);
            double num=(2*mu1*mu2+C1)*(2*cov+C2);
            double den=(mu1*mu1+mu2*mu2+C1)*(s1+s2+C2);
            if(den>1e-20){ssim+=num/den;windows++;}
        }
    }
    return windows>0?(float)(ssim/windows):1.0f;
}

static float evaluate_ssim(const vector<float>& vx,const vector<float>& vy,const vector<float>& vz,
                           const vector<int>& fi,const vector<int>& fj,const vector<int>& fk,
                           const vector<ViewImage>& ref,int res){
    float total=0;
    for(int v=0;v<6;v++){
        ViewImage cur=render_view(vx,vy,vz,fi,fj,fk,v,res);
        const ViewImage& R=ref[v];
        vector<float> AR(3*res*res),BR(3*res*res);
        for(int i=0;i<res*res;i++){
            AR[i]=(R.nx[i]+1.0f)*127.5f;BR[i]=(cur.nx[i]+1.0f)*127.5f;
            AR[res*res+i]=(R.ny[i]+1.0f)*127.5f;BR[res*res+i]=(cur.ny[i]+1.0f)*127.5f;
            AR[2*res*res+i]=(R.nz[i]+1.0f)*127.5f;BR[2*res*res+i]=(cur.nz[i]+1.0f)*127.5f;
        }
        float ssim_n=(ssim_channel(AR.data(),BR.data(),R.fg,res)+ssim_channel(AR.data()+res*res,BR.data()+res*res,R.fg,res)+ssim_channel(AR.data()+2*res*res,BR.data()+2*res*res,R.fg,res))/3.0f;
        float ssim_d=ssim_channel(R.depth.data(),cur.depth.data(),R.fg,res);
        total+=0.5f*ssim_n+0.5f*ssim_d;
    }
    return total/6.0f;
}

// ---------------------------------------------------------------------------
// EC core (returns output mesh)
// ---------------------------------------------------------------------------
static void ec_simplify(const vector<float>& ivx,const vector<float>& ivy,const vector<float>& ivz,
                        const vector<int>& ifi,const vector<int>& ifj,const vector<int>& ifk,
                        int target_nv,float haus_limit2,
                        vector<float>& ovx,vector<float>& ovy,vector<float>& ovz,
                        vector<int>& ofi,vector<int>& ofj,vector<int>& ofk){
    int nv=(int)ivx.size(),nf=(int)ifi.size();
    vector<float> vx(ivx),vy(ivy),vz(ivz);
    vector<int> fi(ifi),fj(ifj),fk(ifk);

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    vector<int> parent(nv);
    vector<float> max_d2(nv,0);
    vector<V3> rep_pos(nv);
    for(int i=0;i<nv;i++){parent[i]=i;rep_pos[i]={vx[i],vy[i],vz[i]};}

    function<int(int)> uf_find=[&](int x){
        while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
        return x;
    };
    auto uf_unite=[&](int a,int b,float nd2,V3 rpos){
        a=uf_find(a);b=uf_find(b);if(a==b)return;
        if(a<b)swap(a,b);parent[a]=b;max_d2[b]=nd2;rep_pos[b]=rpos;
    };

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
            V3 va{vx[a],vy[a],vz[a]},vb{vx[b],vy[b],vz[b]};
            edges.push_back({len2(vb-va),a,b});
        }
    }
    sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;
    const int MAX_STALE=200000;
    int ei=0,stale=0;
    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>MAX_STALE)break;continue;}
        int ra=uf_find(e.a),rb=uf_find(e.b);
        if(ra==rb)continue;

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

        V3 rA=rep_pos[ra],rB=rep_pos[rb];
        float dA=sqrtf(max_d2[ra]),dB=sqrtf(max_d2[rb]);
        V3 dir=rB-rA;float L2=len2(dir);
        if(L2<1e-20f){stale++;continue;}
        float L=sqrtf(L2);
        float t_opt=(dB-dA+L)/(2.0f*L);
        if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
        V3 new_pos=rA+(rB-rA)*t_opt;
        float ndA=dA+t_opt*L,ndB=dB+(1.0f-t_opt)*L;
        float nd2=max(ndA*ndA,ndB*ndB);
        if(nd2>haus_limit2){stale++;continue;}

        int keep=e.a,rem=e.b;v_alive[rem]=0;
        vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;

        for(int fid:vf[rem]){
            if(!f_alive[fid])continue;
            int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
            if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;
            if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;}
            else{
                V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};
                if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;
            }
        }
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);

        vector<int> clean_vf;
        for(int fid:vf[keep])if(f_alive[fid]){
            V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},
               p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},
               p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
            if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;
            else clean_vf.push_back(fid);
        }
        vf[keep].swap(clean_vf);
        uf_unite(keep,rem,nd2,new_pos);
        cur_nv--;stale=0;
    }

    // planar cleanup (v278 style)
    {
        float dot_thr=0.998f;
        vector<Edge> planar_edges;
        unordered_set<uint64_t,KH> planar_seen;
        for(int i=0;i<nf;i++)if(f_alive[i]){
            int vv[3]={fi[i],fj[i],fk[i]};
            for(int k=0;k<3;k++){
                int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);
                uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
                if(planar_seen.insert(key).second)planar_edges.push_back({len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});
            }
        }
        sort(planar_edges.begin(),planar_edges.end(),[](const Edge&x,const Edge&y){return x.cost<y.cost;});
        for(const Edge&e:planar_edges){
            int a=e.a,b=e.b;if(!v_alive[a]||!v_alive[b])continue;
            int incident=0;for(int id:vf[a])if(f_alive[id])if(fi[id]==b||fj[id]==b||fk[id]==b)incident++;
            if(incident<2)continue;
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
                if(!have){ref=n;have=true;}else if(dot(ref,n)<dot_thr)flat=false;
            };
            for(int id:vf[a])check_face(id);for(int id:vf[b])check_face(id);
            if(!flat||!have)continue;
            int keep=a,rem=b;v_alive[rem]=0;
            vx[keep]=0.5f*(vx[keep]+vx[rem]);vy[keep]=0.5f*(vy[keep]+vy[rem]);vz[keep]=0.5f*(vz[keep]+vz[rem]);
            for(int id:vf[rem])if(f_alive[id]){
                if(fi[id]==rem)fi[id]=keep;if(fj[id]==rem)fj[id]=keep;if(fk[id]==rem)fk[id]=keep;
                if(fi[id]==fj[id]||fj[id]==fk[id]||fi[id]==fk[id])f_alive[id]=0;
            }
            for(int id:vf[rem])if(f_alive[id])vf[keep].push_back(id);
            vector<int> clean;for(int id:vf[keep])if(f_alive[id])clean.push_back(id);vf[keep].swap(clean);
        }
    }

    vector<int> remap(nv,-1);
    ovx.clear();ovy.clear();ovz.clear();
    for(int i=0;i<nv;i++)if(v_alive[i]){remap[i]=(int)ovx.size();ovx.push_back(vx[i]);ovy.push_back(vy[i]);ovz.push_back(vz[i]);}
    ofi.clear();ofj.clear();ofk.clear();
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

    // Large mesh: copy input and decide path.
    vector<float> ivx(sx,sx+nv),ivy(sy,sy+nv),ivz(sz,sz+nv);
    vector<int> ifi_vec(ifi,ifi+nf),ifj_vec(ifj,ifj+nf),ifk_vec(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    float xmn=ivx[0],xmx=ivx[0],ymn=ivy[0],ymx=ivy[0],zmn=ivz[0],zmx=ivz[0];
    for(int i=0;i<nv;i++){xmn=min(xmn,ivx[i]);xmx=max(xmx,ivx[i]);ymn=min(ymn,ivy[i]);ymx=max(ymx,ivy[i]);zmn=min(zmn,ivz[i]);zmx=max(zmx,ivz[i]);}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));

    if(nv>100000){
        // >100k: EC target-insensitive, use proven v278 path.
        float haus_limit2=(0.050f*diag)*(0.050f*diag);
        int target_nv=max(100,nv/20);
        vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
        ec_simplify(ivx,ivy,ivz,ifi_vec,ifj_vec,ifk_vec,target_nv,haus_limit2,ovx,ovy,ovz,ofi,ofj,ofk);
        string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
        int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
        for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
        for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
        fwrite(out.data(),1,out.size(),stdout);
        return 0;
    }

    // 45k-100k: binary search target guided by low-res SSIM.
    const int RES=128;
    const float SSIM_THR=0.940f;
    vector<ViewImage> ref;
    for(int v=0;v<6;v++)ref.push_back(render_view(ivx,ivy,ivz,ifi_vec,ifj_vec,ifk_vec,v,RES));
    float base_ssim=evaluate_ssim(ivx,ivy,ivz,ifi_vec,ifj_vec,ifk_vec,ref,RES);
    fprintf(stderr,"v326 ref SSIM=%.4f\n",base_ssim);

    float haus_limit2=(0.020f*diag)*(0.020f*diag);
    int lo=max(100,(int)ceilf(0.10f*nv));   // aggressive low
    int hi=max(100,(int)ceilf(0.50f*nv));   // proven high (v278)
    int best_target=hi;
    vector<float> best_vx,best_vy,best_vz;
    vector<int> best_fi,best_fj,best_fk;

    // Always accept the proven target.
    ec_simplify(ivx,ivy,ivz,ifi_vec,ifj_vec,ifk_vec,hi,haus_limit2,best_vx,best_vy,best_vz,best_fi,best_fj,best_fk);

    int iter=0;
    while(lo<=hi && iter<8){
        iter++;
        int mid=lo+(hi-lo)/2;
        vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
        ec_simplify(ivx,ivy,ivz,ifi_vec,ifj_vec,ifk_vec,mid,haus_limit2,ovx,ovy,ovz,ofi,ofj,ofk);
        float s=evaluate_ssim(ovx,ovy,ovz,ofi,ofj,ofk,ref,RES);
        fprintf(stderr,"v326 iter %d target=%d nv'=%d SSIM=%.4f\n",iter,mid,(int)ovx.size(),s);
        if(s>=SSIM_THR){
            best_target=mid;
            best_vx.swap(ovx);best_vy.swap(ovy);best_vz.swap(ovz);
            best_fi.swap(ofi);best_fj.swap(ofj);best_fk.swap(ofk);
            hi=mid-1;
        }else{
            lo=mid+1;
        }
    }
    fprintf(stderr,"v326 chosen target=%d nv'=%d\n",best_target,(int)best_vx.size());

    string out;out.reserve(best_vx.size()*40+best_fi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)best_vx.size(),(int)best_fi.size());out.append(l,nn);
    for(int i=0;i<(int)best_vx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",best_vx[i],best_vy[i],best_vz[i]);out.append(l,nn);}
    for(int i=0;i<(int)best_fi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",best_fi[i]+1,best_fj[i]+1,best_fk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
