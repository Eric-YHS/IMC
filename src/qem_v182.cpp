// IMC 2026 v182 - QEM edge collapse with TARGET VERTEX COUNT, NO Hausdorff constraint
// Strategy: collapse edges in QEM error order until we reach V_target ~ 0.59*V
// Keep topology constraints (link condition, same-component) for mesh quality
// This tests whether Hausdorff constraint is the real bottleneck or not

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
    int target_nv = max(4, (int)(nv * 0.58));

    fprintf(stderr,"v182: nv=%d nf=%d diag=%.3f target_nv=%d (QEM no-Hausdorff EC)\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // Build adjacency
    vector<vector<int>> v2e(nv);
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
    for(int i=0;i<nf;i++){
        get_edge(fi[i],fj[i]);get_edge(fj[i],fk[i]);get_edge(fk[i],fi[i]);
    }

    // QEM quadrics
    struct Q{float a11,a12,a13,a22,a23,a33,b1,b2,b3,c;};
    auto qem_error=[&](Q&q,V3&p)->float{
        return q.a11*p.x*p.x + 2*q.a12*p.x*p.y + 2*q.a13*p.x*p.z
             + q.a22*p.y*p.y + 2*q.a23*p.y*p.z + q.a33*p.z*p.z
             + 2*q.b1*p.x + 2*q.b2*p.y + 2*q.b3*p.z + q.c;
    };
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

    // Edge list with QEM cost
    struct Edge{int a,b;float cost;};
    vector<Edge> edges;
    for(int i=0;i<(int)ea.size();i++){
        int a=ea[i],b=eb[i];
        V3 mid{(vx[a]+vx[b])*0.5f,(vy[a]+vy[b])*0.5f,(vz[a]+vz[b])*0.5f};
        float err = qem_error(quad[a],mid) + qem_error(quad[b],mid);
        edges.push_back({a,b,err});
    }
    sort(edges.begin(),edges.end(),[](Edge&e1,Edge&e2){return e1.cost<e2.cost;});

    vector<char> alive(nv,1);
    int alive_count = nv;

    // Pass over edges, collapse until target reached
    for(int pass=0;pass<20;pass++){
        if(alive_count <= target_nv) break;
        bool any=false;
        for(auto&e:edges){
            if(alive_count <= target_nv) break;
            int a=e.a,b=e.b;
            if(!alive[a]||!alive[b])continue;
            int ra=find(a),rb=find(b);
            if(ra==rb)continue;

            // Link condition (strict, for mesh quality)
            int cn=0;
            for(int ei:v2e[a]){int o=ea[ei]==a?eb[ei]:ea[ei];if(alive[o]&&find(o)!=ra&&find(o)!=rb)cn++;}
            for(int ei:v2e[b]){int o=ea[ei]==b?eb[ei]:ea[ei];if(alive[o]&&find(o)!=ra&&find(o)!=rb)cn++;}
            if(cn>2)continue;

            // Compute QEM optimal position
            Q qm;
            qm.a11=quad[a].a11+quad[b].a11;qm.a12=quad[a].a12+quad[b].a12;qm.a13=quad[a].a13+quad[b].a13;
            qm.a22=quad[a].a22+quad[b].a22;qm.a23=quad[a].a23+quad[b].a23;qm.a33=quad[a].a33+quad[b].a33;
            qm.b1=quad[a].b1+quad[b].b1;qm.b2=quad[a].b2+quad[b].b2;qm.b3=quad[a].b3+quad[b].b3;
            qm.c=quad[a].c+quad[b].c;

            V3 np{(vx[a]+vx[b])*0.5f,(vy[a]+vy[b])*0.5f,(vz[a]+vz[b])*0.5f};
            // Try to solve for optimal position
            float det = qm.a11*(qm.a22*qm.a33 - qm.a23*qm.a23)
                      - qm.a12*(qm.a12*qm.a33 - qm.a23*qm.a13)
                      + qm.a13*(qm.a12*qm.a23 - qm.a22*qm.a13);
            if(fabsf(det) > 1e-20f){
                float inv_det = 1.0f/det;
                float x = -(qm.b1*(qm.a22*qm.a33 - qm.a23*qm.a23)
                          - qm.a12*(qm.b2*qm.a33 - qm.a23*qm.b3)
                          + qm.a13*(qm.b2*qm.a23 - qm.a22*qm.b3)) * inv_det;
                float y = -(qm.a11*(qm.b2*qm.a33 - qm.a23*qm.b3)
                          - qm.b1*(qm.a12*qm.a33 - qm.a23*qm.a13)
                          + qm.a13*(qm.a12*qm.b3 - qm.b2*qm.a13)) * inv_det;
                float z = -(qm.a11*(qm.a22*qm.b3 - qm.b2*qm.a23)
                          - qm.a12*(qm.a12*qm.b3 - qm.b2*qm.a13)
                          + qm.b1*(qm.a12*qm.a23 - qm.a22*qm.a13)) * inv_det;
                if(isfinite(x)&&isfinite(y)&&isfinite(z)) np={x,y,z};
            }

            // Collapse (no Hausdorff check!)
            alive[b]=0;uf[rb]=ra;
            quad[a]=qm;
            vx[a]=np.x;vy[a]=np.y;vz[a]=np.z;
            alive_count--;
            any=true;
        }
        if(!any)break;
    }

    fprintf(stderr,"v182: alive_count=%d target=%d\n",alive_count,target_nv);

    // Build output
    vector<int> aidx(nv,-1);
    vector<float> ovx,ovy,ovz;
    for(int i=0;i<nv;i++){
        int r=find(i);
        if(alive[i]&&aidx[r]<0){
            aidx[r]=(int)ovx.size();
            ovx.push_back(vx[i]);ovy.push_back(vy[i]);ovz.push_back(vz[i]);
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
    fprintf(stderr,"v182 output: nv=%d nf=%d score=%.2f\n",(int)fvx.size(),(int)ffi.size(),score_est);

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
