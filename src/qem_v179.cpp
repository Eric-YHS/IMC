// IMC 2026 v179 - Curvature-adaptive edge collapse
// Key insight: flat regions can be simplified more aggressively without hurting SSIM.
// Scale Hausdorff tolerance by local curvature: flat=high tol, curved=low tol.
// This preserves visual quality where it matters.

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <unordered_map>
#include <algorithm>
#include <numeric>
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
    float base_haus2=(0.05f*diag)*(0.05f*diag);
    // Tolerance range: flat regions get up to 1.4x, sharp features get 0.6x
    float haus2_min=base_haus2*0.36f; // 0.6^2
    float haus2_max=base_haus2*1.96f; // 1.4^2

    fprintf(stderr,"v179: nv=%d nf=%d diag=%.3f (curvature-adaptive tolerance)\n",nv,nf,diag);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // Build adjacency
    vector<vector<int>> v2f(nv),v2e(nv);
    unordered_map<uint64_t,int,KH> edge_map;
    vector<int> ea,eb;

    auto get_edge=[&](int a,int b)->int{
        if(a>b)swap(a,b);
        uint64_t key=((uint64_t)a<<32)|(uint64_t)b;
        auto it=edge_map.find(key);
        if(it!=edge_map.end())return it->second;
        int ei=(int)ea.size();
        ea.push_back(a);eb.push_back(b);
        v2e[a].push_back(ei);v2e[b].push_back(ei);
        edge_map[key]=ei;
        return ei;
    };

    vector<V3> fnorm(nf);
    for(int i=0;i<nf;i++){
        v2f[fi[i]].push_back(i);v2f[fj[i]].push_back(i);v2f[fk[i]].push_back(i);
        get_edge(fi[i],fj[i]);get_edge(fj[i],fk[i]);get_edge(fk[i],fi[i]);
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);float l=len(n);
        if(l>1e-30f){n.x/=l;n.y/=l;n.z/=l;}
        fnorm[i]=n;
    }

    // Compute per-vertex curvature (max angle between incident face normals)
    vector<float> curvature(nv,0);
    for(int i=0;i<nv;i++){
        if(v2f[i].size()<2)continue;
        float max_cos=-1;
        for(int j=0;j<(int)v2f[i].size();j++){
            for(int k=j+1;k<(int)v2f[i].size();k++){
                V3 n1=fnorm[v2f[i][j]],n2=fnorm[v2f[i][k]];
                float cs=n1.x*n2.x+n1.y*n2.y+n1.z*n2.z;
                if(cs>max_cos)max_cos=cs;
            }
        }
        // curvature = 1 - max_cos(n1,n2). Ranges from 0 (flat) to 2 (sharp)
        curvature[i]=1.0f-max_cos;
    }

    // Per-vertex adaptive tolerance: more tolerance in flat regions
    vector<float> vert_haus2(nv);
    for(int i=0;i<nv;i++){
        // Map curvature to tolerance: flat (curv=0) → haus2_max, sharp (curv=2) → haus2_min
        float curv=curvature[i];
        if(curv>2)curv=2;
        float t=curv/2.0f; // 0=flat, 1=sharp
        float tol2=haus2_min+(haus2_max-haus2_min)*(1-t)*(1-t); // quadratic falloff
        vert_haus2[i]=tol2;
    }

    fprintf(stderr,"v179: tol range [%.4f, %.4f] diag, avg curv=%.4f\n",
        sqrtf(haus2_min)/diag,sqrtf(haus2_max)/diag,
        accumulate(curvature.begin(),curvature.end(),0.0f)/nv);

    // QEM quadrics
    struct Q{float a11,a12,a13,a22,a23,a33,b1,b2,b3,c;};
    vector<Q> quad(nv);
    for(int i=0;i<nv;i++)quad[i]={0,0,0,0,0,0,0,0,0,0};
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);float l=len(n);if(l<1e-30f)continue;
        n.x/=l;n.y/=l;n.z/=l;
        float d=-dot(n,p0),a=n.x,b=n.y,c=n.z;
        Q q={a*a,a*b,a*c,b*b,b*c,c*c,a*d,b*d,c*d,d*d};
        for(int j=0;j<3;j++){
            int v=(j==0?fi[i]:j==1?fj[i]:fk[i]);
            quad[v].a11+=q.a11;quad[v].a12+=q.a12;quad[v].a13+=q.a13;
            quad[v].a22+=q.a22;quad[v].a23+=q.a23;quad[v].a33+=q.a33;
            quad[v].b1+=q.b1;quad[v].b2+=q.b2;quad[v].b3+=q.b3;
            quad[v].c+=q.c;
        }
    }

    // Union-Find
    vector<int> uf(nv);for(int i=0;i<nv;i++)uf[i]=i;
    auto find=[&](int x)->int{while(uf[x]!=x){uf[x]=uf[uf[x]];x=uf[x];}return x;};

    vector<float> comp_haus(nv,0),cmp_x=vx,cmp_y=vy,cmp_z=vz;

    // Edges sorted shortest first
    struct Edge{int a,b;float cost;};
    vector<Edge> edges;
    for(int i=0;i<(int)ea.size();i++){
        float elen2=len2({vx[eb[i]]-vx[ea[i]],vy[eb[i]]-vy[ea[i]],vz[eb[i]]-vz[ea[i]]});
        edges.push_back({ea[i],eb[i],elen2});
    }
    sort(edges.begin(),edges.end(),[](Edge&e1,Edge&e2){return e1.cost<e2.cost;});

    vector<char> alive(nv,1);
    for(int pass=0;pass<10;pass++){
        bool any=false;
        for(auto&e:edges){
            int a=e.a,b=e.b;
            if(!alive[a]||!alive[b])continue;
            int ra=find(a),rb=find(b);
            if(ra==rb)continue;

            // Chain bound
            V3 va{cmp_x[ra],cmp_y[ra],cmp_z[ra]},vb{cmp_x[rb],cmp_y[rb],cmp_z[rb]};
            float L=len({vb.x-va.x,vb.y-va.y,vb.z-va.z});
            float dA=comp_haus[ra],dB=comp_haus[rb];
            float max_nd=(dA+dB+L)/2.0f;

            // Adaptive tolerance: use the MORE PERMISSIVE of the two vertices
            float adaptive_haus2=max(vert_haus2[a],vert_haus2[b]);
            if(max_nd*max_nd>adaptive_haus2)continue;

            // Link condition (strict)
            int cn=0;
            for(int ei:v2e[a]){int o=ea[ei]==a?eb[ei]:ea[ei];if(alive[o]&&find(o)!=ra&&find(o)!=rb)cn++;}
            for(int ei:v2e[b]){int o=ea[ei]==b?eb[ei]:ea[ei];if(alive[o]&&find(o)!=ra&&find(o)!=rb)cn++;}
            if(cn>2)continue;

            float t_opt=(dB-dA+L)/(2*L);
            if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
            V3 np={va.x+t_opt*(vb.x-va.x),va.y+t_opt*(vb.y-va.y),va.z+t_opt*(vb.z-va.z)};
            float nh=dA+t_opt*L;if(dB+(1-t_opt)*L>nh)nh=dB+(1-t_opt)*L;

            alive[b]=0;uf[rb]=ra;
            cmp_x[ra]=np.x;cmp_y[ra]=np.y;cmp_z[ra]=np.z;
            comp_haus[ra]=nh;
            any=true;
        }
        if(!any)break;
    }

    // Build output
    vector<int> aidx(nv,-1);
    vector<float> ovx,ovy,ovz;
    for(int i=0;i<nv;i++){
        int r=find(i);
        if(alive[i]&&aidx[r]<0){
            aidx[r]=(int)ovx.size();
            ovx.push_back(cmp_x[r]);ovy.push_back(cmp_y[r]);ovz.push_back(cmp_z[r]);
        }
    }

    unordered_set<uint64_t,KH> fset;
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++){
        int ra=find(fi[i]),rb=find(fj[i]),rc=find(fk[i]);
        int a=aidx[ra],b=aidx[rb],c=aidx[rc];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        V3 p0{ovx[a],ovy[a],ovz[a]},p1{ovx[b],ovy[b],ovz[b]},p2{ovx[c],ovy[c],ovz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        int mn=min({a,b,c}),mxv=max({a,b,c}),md=a+b+c-mn-mxv;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mxv;
        if(fset.count(key))continue;
        fset.insert(key);
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }

    vector<char> used(ovx.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> remap(ovx.size(),-1);
    vector<float> fvx,fvy,fvz;
    for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap[i]=(int)fvx.size();fvx.push_back(ovx[i]);fvy.push_back(ovy[i]);fvz.push_back(ovz[i]);}
    vector<int> ffi,ffj,ffk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        ffi.push_back(a);ffj.push_back(b);ffk.push_back(c);
    }

    float score_est=100.0f*(1.0f-(float)fvx.size()/(float)nv);
    fprintf(stderr,"v179 output: nv=%d nf=%d score=%.2f\n",(int)fvx.size(),(int)ffi.size(),score_est);

    if(ffi.size()<4||fvx.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

    string out;out.reserve(fvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)fvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)fvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",fvx[i],fvy[i],fvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
