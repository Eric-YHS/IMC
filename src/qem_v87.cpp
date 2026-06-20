// IMC 2026 v87 - Two-Stage: G=20 Clustering + QEM without LC
// Stage 1: Uniform G=20 clustering (fast, produces valid manifold, 8000 vertices)
// Stage 2: QEM edge collapse without link condition on the clustered mesh
//   - Smaller mesh (8000 vs 10000 vertices) → faster, fewer topology issues
//   - Target: max(200, nv_original/10) ~ 1000 vertices → V'/V ≈ 0.1 → score ≈ 90
//   - NM edge check per collapse (simulate in 1-ring)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <queue>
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

static void bfsNormals(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                        vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size(),nv=(int)vx.size();if(nf==0)return;
    unordered_map<uint64_t,vector<int>,KH> ef;
    for(int i=0;i<nf;i++){int v[3]={fi[i],fj[i],fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            ef[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);}}
    vector<vector<int>> adj(nf),adj_dir(nf);
    for(int i=0;i<nf;i++){int v[3]={fi[i],fj[i],fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];int mn=min(a,b),mx=max(a,b);
            uint64_t key=((uint64_t)(uint32_t)mn<<32)|(uint32_t)mx;
            auto it=ef.find(key);int nb=-1;
            if(it!=ef.end()){for(int fid:it->second)if(fid!=i){nb=fid;break;}}
            adj[i].push_back(nb);
            if(nb>=0){int nv0=fi[nb],nv1=fj[nb],nv2=fk[nb];
                for(int nk=0;nk<3;nk++){int na=nv0,nb2=nv1;if(nk==1){na=nv1;nb2=nv2;}if(nk==2){na=nv2;nb2=nv0;}
                    if((na==a&&nb2==b)||(na==b&&nb2==a)){adj_dir[i].push_back((na==a&&nb2==b)?1:-1);break;}}}
            else{adj_dir[i].push_back(0);}}}
    vector<char> vis(nf,0);vector<int> q;q.reserve(nf);
    float best_z=-1e38f;int seed=-1;
    for(int i=0;i<nf;i++){float cz=(vz[fi[i]]+vz[fj[i]]+vz[fk[i]])/3.0f;if(cz>best_z){best_z=cz;seed=i;}}
    if(seed>=0){vis[seed]=1;q.push_back(seed);
        V3 v0{vx[fi[seed]],vy[fi[seed]],vz[fi[seed]]},v1{vx[fj[seed]],vy[fj[seed]],vz[fj[seed]]},v2{vx[fk[seed]],vy[fk[seed]],vz[fk[seed]]};
        if(cross(v1-v0,v2-v0).z<0){swap(fj[seed],fk[seed]);}}
    for(int qi=0;qi<(int)q.size();qi++){int f=q[qi];int v[3]={fi[f],fj[f],fk[f]};
        for(int k=0;k<3;k++){int nb=adj[f][k];if(nb<0||vis[nb])continue;vis[nb]=1;q.push_back(nb);
            if(adj_dir[f][k]==1){swap(fj[nb],fk[nb]);}}}
    float cx=0,cy=0,cz=0;for(int i=0;i<nv;i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}cx/=nv;cy/=nv;cz/=nv;
    for(int seed2=0;seed2<nf;seed2++){if(vis[seed2])continue;vis[seed2]=1;q.push_back(seed2);
        float fcx=(vx[fi[seed2]]+vx[fj[seed2]]+vx[fk[seed2]])/3,fcy=(vy[fi[seed2]]+vy[fj[seed2]]+vy[fk[seed2]])/3,fcz=(vz[fi[seed2]]+vz[fj[seed2]]+vz[fk[seed2]])/3;
        V3 v0{vx[fi[seed2]],vy[fi[seed2]],vz[fi[seed2]]},v1{vx[fj[seed2]],vy[fj[seed2]],vz[fj[seed2]]},v2{vx[fk[seed2]],vy[fk[seed2]],vz[fk[seed2]]};
        if(dot(cross(v1-v0,v2-v0),V3{cx-fcx,cy-fcy,cz-fcz})>0){swap(fj[seed2],fk[seed2]);}
        for(int qi2=(int)q.size()-1;qi2<(int)q.size();qi2++){int f2=q[qi2];int vv[3]={fi[f2],fj[f2],fk[f2]};
            for(int kk=0;kk<3;kk++){int nb2=adj[f2][kk];if(nb2<0||vis[nb2])continue;vis[nb2]=1;q.push_back(nb2);
                if(adj_dir[f2][kk]==1){swap(fj[nb2],fk[nb2]);}}}}
}

static void deleteNMfaces(vector<int>&fi,vector<int>&fj,vector<int>&fk,
                           const vector<float>&vx,const vector<float>&vy,const vector<float>&vz){
    int nf=(int)fi.size();if(nf==0)return;
    unordered_map<uint64_t,vector<int>,KH> ef;
    for(int i=0;i<nf;i++){
        int a=fi[i],b=fj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fj[i];b=fk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fk[i];b=fi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
    }
    vector<char> keep(nf,1);
    for(int iter=0;iter<5;iter++){
        ef.clear();
        for(int i=0;i<nf;i++)if(keep[i]){
            int a=fi[i],b=fj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
            a=fj[i];b=fk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
            a=fk[i];b=fi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        }
        bool changed=false;
        for(auto&kv:ef){
            if(kv.second.size()<=2)continue;
            vector<pair<float,int>> rk;
            for(int fid:kv.second){
                V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
                rk.emplace_back(-len2(cross(p1-p0,p2-p0)),fid);
            }
            sort(rk.begin(),rk.end());
            for(int k=2;k<(int)rk.size();k++){keep[rk[k].second]=0;changed=true;}
        }
        if(!changed)break;
    }
    vector<int> nfi,nfj,nfk;nfi.reserve(nf);nfj.reserve(nf);nfk.reserve(nf);
    for(int i=0;i<nf;i++)if(keep[i]){nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);
}

static void cleanup(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                    vector<int>&fi,vector<int>&fj,vector<int>&fk){
    {vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int a=fi[i],b=fj[i],c=fk[i];
        if(a==b||b==c||a==c)continue;
        V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    if(fi.empty())return;
    {unordered_set<uint64_t,KH> seen;vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int mn=min({fi[i],fj[i],fk[i]}),mx=max({fi[i],fj[i],fk[i]});
        int md=fi[i]+fj[i]+fk[i]-mn-mx;uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(!seen.count(key)){seen.insert(key);nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    {vector<char> used(vx.size(),0);for(int i=0;i<(int)fi.size();i++){used[fi[i]]=1;used[fj[i]]=1;used[fk[i]]=1;}
    vector<int> remap(vx.size(),-1);vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(vx[i]);nvy.push_back(vy[i]);nvz.push_back(vz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
}

// QEM quadric matrix (symmetric 4×4 upper triangular)
struct QMat{
    float a11,a12,a13,a14,a22,a23,a24,a33,a34,a44;
    QMat():a11(0),a12(0),a13(0),a14(0),a22(0),a23(0),a24(0),a33(0),a34(0),a44(0){}
    QMat(float p11,float p12,float p13,float p14,float p22,float p23,float p24,float p33,float p34,float p44)
        :a11(p11),a12(p12),a13(p13),a14(p14),a22(p22),a23(p23),a24(p24),a33(p33),a34(p34),a44(p44){}
};
inline QMat operator+(const QMat&a,const QMat&b){
    return {a.a11+b.a11,a.a12+b.a12,a.a13+b.a13,a.a14+b.a14,
            a.a22+b.a22,a.a23+b.a23,a.a24+b.a24,
            a.a33+b.a33,a.a34+b.a34,a.a44+b.a44};}
inline float qemError(const QMat&q,float x,float y,float z){
    return q.a11*x*x+2*q.a12*x*y+2*q.a13*x*z+2*q.a14*x
          +q.a22*y*y+2*q.a23*y*z+2*q.a24*y
          +q.a33*z*z+2*q.a34*z+q.a44;}

// Cramer's rule for optimal QEM position
static V3 qemOptimal(const QMat&q){
    float a11=q.a11,a12=q.a12,a13=q.a13,a14=-q.a14;
    float a22=q.a22,a23=q.a23,a24=-q.a24;
    float a33=q.a33,a34=-q.a34;
    float det=a11*(a22*a33-a23*a23)-a12*(a12*a33-a13*a23)+a13*(a12*a23-a13*a22);
    if(fabsf(det)<1e-30f)return{0,0,0};
    float d1=a14*(a22*a33-a23*a23)-a12*(a24*a33-a23*a34)+a13*(a24*a23-a22*a34);
    float d2=a11*(a24*a33-a34*a23)-a14*(a12*a33-a13*a23)+a13*(a12*a34-a24*a13);
    float d3=a11*(a22*a34-a23*a24)-a12*(a12*a34-a13*a24)+a14*(a12*a23-a13*a22);
    return {d1/det,d2/det,d3/det};
}

// Stage 1: G=20 uniform clustering
static void stage1_cluster(float xmn,float xmx,float ymn,float ymx,float zmn,float zmx,
                            const float*sx,const float*sy,const float*sz,
                            const int*ifi,const int*ifj,const int*ifk,
                            int nv,int nf,
                            vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                            vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    int G=20;
    float csx=(xmx-xmn)/G,csy=(ymx-ymn)/G,csz=(zmx-zmn)/G;
    float icx=1.0f/csx,icy=1.0f/csy,icz=1.0f/csz;

    unordered_map<uint64_t,vector<int>,KH> cell_verts;
    for(int i=0;i<nv;i++){
        int cx=(int)((sx[i]-xmn)*icx);if(cx>=G)cx=G-1;if(cx<0)cx=0;
        int cy=(int)((sy[i]-ymn)*icy);if(cy>=G)cy=G-1;if(cy<0)cy=0;
        int cz=(int)((sz[i]-zmn)*icz);if(cz>=G)cz=G-1;if(cz<0)cz=0;
        cell_verts[((uint64_t)(uint32_t)cx<<40)|((uint64_t)(uint32_t)cy<<20)|(uint32_t)cz].push_back(i);
    }

    vector<int> rep(nv,-1);
    ovx.clear();ovy.clear();ovz.clear();
    for(auto&kv:cell_verts){
        float cx_c=xmn+(float)(kv.first>>40)*csx+csx*0.5f;
        float cy_c=ymn+(float)((kv.first>>20)&0xFFFFF)*csy+csy*0.5f;
        float cz_c=zmn+(float)(kv.first&0xFFFFF)*csz+csz*0.5f;
        int best=-1;float best_d2=1e38f;
        for(int vi:kv.second){float d2=(sx[vi]-cx_c)*(sx[vi]-cx_c)+(sy[vi]-cy_c)*(sy[vi]-cy_c)+(sz[vi]-cz_c)*(sz[vi]-cz_c);if(d2<best_d2){best_d2=d2;best=vi;}}
        if(best<0)continue;
        int oi=(int)ovx.size();ovx.push_back(sx[best]);ovy.push_back(sy[best]);ovz.push_back(sz[best]);
        for(int vi:kv.second)rep[vi]=oi;
    }
    ofi.clear();ofj.clear();ofk.clear();
    for(int i=0;i<nf;i++){int a=rep[ifi[i]],b=rep[ifj[i]],c=rep[ifk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);}
}

// Stage 2: QEM edge collapse without LC
static void stage2_qem(vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                        vector<int>&ofi,vector<int>&ofj,vector<int>&ofk,
                        int target_v,float diag){
    int nv=(int)ovx.size(),nf=(int)ofi.size();
    if(nv<=target_v||nf<4)return;

    float haus_limit2=(0.05f*diag)*(0.05f*diag);

    // Build vertex→face adjacency
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[ofi[i]].push_back(i);vf[ofj[i]].push_back(i);vf[ofk[i]].push_back(i);}

    // Compute quadrics
    vector<QMat> quad(nv);
    for(int i=0;i<nf;i++){
        V3 p0{ovx[ofi[i]],ovy[ofi[i]],ovz[ofi[i]]},
           p1{ovx[ofj[i]],ovy[ofj[i]],ovz[ofj[i]]},
           p2{ovx[ofk[i]],ovy[ofk[i]],ovz[ofk[i]]};
        V3 n=cross(p1-p0,p2-p0);float area=len(n);
        if(area<1e-20f)continue;
        float a=n.x/area,b=n.y/area,c=n.z/area,d=-dot({a,b,c},p0);
        float w=area*0.5f;
        QMat q(a*a*w,a*b*w,a*c*w,a*d*w,b*b*w,b*c*w,b*d*w,c*c*w,c*d*w,d*d*w);
        quad[ofi[i]]=quad[ofi[i]]+q;quad[ofj[i]]=quad[ofj[i]]+q;quad[ofk[i]]=quad[ofk[i]]+q;
    }

    // Build edge set
    unordered_map<uint64_t,float,KH> edge_cost;
    for(int i=0;i<nf;i++)for(int k=0;k<3;k++){
        int a=ofi[i],b=ofj[i];if(k==1){a=ofj[i];b=ofk[i];}if(k==2){a=ofk[i];b=ofi[i];}
        if(a>b)swap(a,b);
        uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
        if(edge_cost.find(key)==edge_cost.end()){
            QMat qm=quad[a]+quad[b];
            V3 opt=qemOptimal(qm);
            float cost=qemError(qm,opt.x,opt.y,opt.z);
            if(cost<0)cost=0;
            edge_cost[key]=cost;
        }
    }

    // Priority queue
    typedef pair<float,uint64_t> HE;
    priority_queue<HE,vector<HE>,greater<HE>> pq;
    for(auto&e:edge_cost)pq.push({e.second,e.first});

    // Union-Find
    vector<int> uf(nv);for(int i=0;i<nv;i++)uf[i]=i;
    auto uf_find=[&](int x)->int{while(uf[x]!=x){uf[x]=uf[uf[x]];x=uf[x];}return x;};

    // Face tracking: which faces are still alive?
    vector<char> face_alive(nf,1);
    int cur_nv=nv;

    // Max distance from representative for Hausdorff tracking
    vector<float> max_d2(nv,0);
    vector<V3> cur_pos(nv);for(int i=0;i<nv;i++)cur_pos[i]={ovx[i],ovy[i],ovz[i]};

    while(cur_nv>target_v && !pq.empty()){
        HE top=pq.top();pq.pop();
        uint64_t key=top.second;
        int a=(int)(key>>32),b=(int)(key&0xFFFFFFFF);
        int ra=uf_find(a),rb=uf_find(b);
        if(ra==rb)continue;

        // Compute optimal position
        QMat qm=quad[ra]+quad[rb];
        V3 opt=qemOptimal(qm);

        // Hausdorff check: distance from opt to BOTH ra and rb positions must be ≤ 5% diag
        float d2_ra=len2(opt-cur_pos[ra]),d2_rb=len2(opt-cur_pos[rb]);
        float new_max_d2=max({max_d2[ra]+d2_ra,max_d2[rb]+d2_rb,max_d2[ra],max_d2[rb]});
        // Conservative: max possible distance = max(max_d2[ra]+d2_ra, max_d2[rb]+d2_rb)
        // Actually: for vertex in ra's group, distance = |v - opt| ≤ |v - cur_pos[ra]| + |cur_pos[ra] - opt|
        float est_max_d2=max(max_d2[ra]+d2_ra,max_d2[rb]+d2_rb);
        if(est_max_d2>haus_limit2)continue;

        // Simulate NM check: build local edge-face map in 1-ring of ra and rb
        // Collect affected faces
        unordered_set<int> affected;
        for(int fi:vf[ra])if(face_alive[fi])affected.insert(fi);
        for(int fi:vf[rb])if(face_alive[fi])affected.insert(fi);

        // Build local edge→face count, replace rb→ra in affected faces
        unordered_map<uint64_t,int,KH> local_ef;
        bool nm_found=false;
        for(int fi:affected){
            int v[3]={ofi[fi],ofj[fi],ofk[fi]};
            // Replace rb with ra
            for(int k=0;k<3;k++){int rv=uf_find(v[k]);if(rv==rb)v[k]=ra;else v[k]=rv;}
            if(v[0]==v[1]||v[1]==v[2]||v[0]==v[2])continue; // degenerate
            for(int k=0;k<3;k++){
                int va=v[k],vb=v[(k+1)%3];if(va>vb)swap(va,vb);
                uint64_t ek=((uint64_t)(uint32_t)va<<32)|(uint32_t)vb;
                local_ef[ek]++;
                if(local_ef[ek]>2){nm_found=true;break;}
            }
            if(nm_found)break;
        }
        if(nm_found)continue;

        // Apply collapse: merge rb into ra
        uf[rb]=ra;
        quad[ra]=qm;
        cur_pos[ra]=opt;
        max_d2[ra]=max(max_d2[ra]+d2_ra,max_d2[rb]+d2_rb);
        cur_nv--;

        // Mark faces with both ra and rb (same vertex after merge) as dead
        for(int fi:vf[rb])if(face_alive[fi]){
            int v[3]={ofi[fi],ofj[fi],ofk[fi]};
            int cnt_ra=0;
            for(int k=0;k<3;k++){int rv=uf_find(v[k]);if(rv==ra)cnt_ra++;}
            if(cnt_ra>=2)face_alive[fi]=0;
        }

        // Merge face lists
        for(int fi:vf[rb])if(face_alive[fi])vf[ra].push_back(fi);

        // Recompute edge costs for edges incident to ra
        unordered_set<uint64_t,KH> neighbors;
        for(int fi:vf[ra])if(face_alive[fi]){
            int vv0=uf_find(ofi[fi]),vv1=uf_find(ofj[fi]),vv2=uf_find(ofk[fi]);
            if(vv0!=ra)neighbors.insert((uint64_t)(uint32_t)min(ra,vv0)<<32|max(ra,vv0));
            if(vv1!=ra)neighbors.insert((uint64_t)(uint32_t)min(ra,vv1)<<32|max(ra,vv1));
            if(vv2!=ra)neighbors.insert((uint64_t)(uint32_t)min(ra,vv2)<<32|max(ra,vv2));
        }

        for(auto&nk:neighbors){
            int nb;
            if((nk>>32)==(uint32_t)ra)nb=(int)(nk&0xFFFFFFFF);
            else nb=(int)(nk>>32);
            QMat qc=quad[ra]+quad[nb];
            V3 o=qemOptimal(qc);
            float cost=qemError(qc,o.x,o.y,o.z);
            if(cost<0)cost=0;
            pq.push({cost,nk});
        }
    }

    // Compact output
    vector<int> new_idx(nv,-1);
    vector<float> nvx,nvy,nvz;
    for(int i=0;i<nv;i++){
        int r=uf_find(i);
        if(uf[r]==r && new_idx[r]<0){
            new_idx[r]=(int)nvx.size();
            nvx.push_back(cur_pos[r].x);nvy.push_back(cur_pos[r].y);nvz.push_back(cur_pos[r].z);
        }
    }
    for(int i=0;i<nv;i++){int r=uf_find(i);new_idx[i]=new_idx[r];}

    vector<int> nfi,nfj,nfk;
    for(int i=0;i<nf;i++)if(face_alive[i]){
        int a=new_idx[ofi[i]],b=new_idx[ofj[i]],c=new_idx[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
    }

    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);
    ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    // AABB
    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=1;i<nv;i++){
        if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];
        if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];
        if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];
    }
    float mgn=max({xmx-xmn,ymx-ymn,zmx-zmn})*0.005f;
    xmn-=mgn;xmx+=mgn;ymn-=mgn;ymx+=mgn;zmn-=mgn;zmx+=mgn;
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));

    // Stage 1: G=20 clustering
    vector<float> ovx,ovy,ovz;
    vector<int> ofi,ofj,ofk;
    stage1_cluster(xmn,xmx,ymn,ymx,zmn,zmx,sx,sy,sz,ifi,ifj,ifk,nv,nf,ovx,ovy,ovz,ofi,ofj,ofk);

    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    int nv1=(int)ovx.size();
    int target_v=max(200,nv/10); // V' ≈ 0.1 × original → score ≈ 90
    if(target_v>nv1)target_v=nv1/2; // At least halve the clustered vertices

    fprintf(stderr,"v87: stage1 nv=%d nf=%d -> target=%d\n",nv1,(int)ofi.size(),target_v);

    // Stage 2: QEM collapse
    if(nv1>target_v && ofi.size()>=4){
        stage2_qem(ovx,ovy,ovz,ofi,ofj,ofk,target_v,diag);
    }

    deleteNMfaces(ofi,ofj,ofk,ovx,ovy,ovz);
    bfsNormals(ovx,ovy,ovz,ofi,ofj,ofk);
    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    float score_est=100.0f*(1.0f-(float)ovx.size()/(float)nv);
    fprintf(stderr,"v87: final nv=%d nf=%d score_est=%.2f\n",(int)ovx.size(),(int)ofi.size(),score_est);

    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
