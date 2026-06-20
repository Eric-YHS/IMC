// IMC 2026 v88 - Direct QEM with Normal Compatibility + Hausdorff Constraint
// Key: No link condition — just normal similarity + Hausdorff bound
// n_a · n_b > cos(60°) = 0.5 prevents collapsing across surface sheets
// Target: ~1000 vertices → V'/V ≈ 0.1 → score ≈ 90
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
    for(int i=0;i<nf;i++){int a=fi[i],b=fj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fj[i];b=fk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fk[i];b=fi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);}
    vector<vector<int>> adj(nf),adj_dir(nf);
    for(int i=0;i<nf;i++){
        for(int k=0;k<3;k++){int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}
            int mn=min(a,b),mx=max(a,b);uint64_t key=((uint64_t)(uint32_t)mn<<32)|mx;
            auto it=ef.find(key);int nb=-1;
            if(it!=ef.end()){for(int fid:it->second)if(fid!=i){nb=fid;break;}}
            adj[i].push_back(nb);
            if(nb>=0){int nv0=fi[nb],nv1=fj[nb],nv2=fk[nb];
                int na=nv0,nb2=nv1;if(k==1){na=nv1;nb2=nv2;}if(k==2){na=nv2;nb2=nv0;}
                if((na==a&&nb2==b)||(na==b&&nb2==a)){adj_dir[i].push_back((na==a&&nb2==b)?1:-1);}else adj_dir[i].push_back(0);}
            else adj_dir[i].push_back(0);}}
    vector<char> vis(nf,0);vector<int> q;q.reserve(nf);
    float best_z=-1e38f;int seed=-1;
    for(int i=0;i<nf;i++){float cz=(vz[fi[i]]+vz[fj[i]]+vz[fk[i]])/3.0f;if(cz>best_z){best_z=cz;seed=i;}}
    if(seed>=0){vis[seed]=1;q.push_back(seed);
        V3 v0{vx[fi[seed]],vy[fi[seed]],vz[fi[seed]]},v1{vx[fj[seed]],vy[fj[seed]],vz[fj[seed]]},v2{vx[fk[seed]],vy[fk[seed]],vz[fk[seed]]};
        if(cross(v1-v0,v2-v0).z<0){swap(fj[seed],fk[seed]);}}
    for(int qi=0;qi<(int)q.size();qi++){int f=q[qi];
        for(int k=0;k<3;k++){int nb=adj[f][k];if(nb<0||vis[nb])continue;vis[nb]=1;q.push_back(nb);
            if(adj_dir[f][k]==1){swap(fj[nb],fk[nb]);}}}
    float cx=0,cy=0,cz=0;for(int i=0;i<nv;i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}cx/=nv;cy/=nv;cz/=nv;
    for(int seed2=0;seed2<nf;seed2++){if(vis[seed2])continue;vis[seed2]=1;q.push_back(seed2);
        float fcx=(vx[fi[seed2]]+vx[fj[seed2]]+vx[fk[seed2]])/3,fcy=(vy[fi[seed2]]+vy[fj[seed2]]+vy[fk[seed2]])/3,fcz=(vz[fi[seed2]]+vz[fj[seed2]]+vz[fk[seed2]])/3;
        V3 v0{vx[fi[seed2]],vy[fi[seed2]],vz[fi[seed2]]},v1{vx[fj[seed2]],vy[fj[seed2]],vz[fj[seed2]]},v2{vx[fk[seed2]],vy[fk[seed2]],vz[fk[seed2]]};
        if(dot(cross(v1-v0,v2-v0),V3{cx-fcx,cy-fcy,cz-fcz})>0){swap(fj[seed2],fk[seed2]);}
        for(int qi2=(int)q.size()-1;qi2<(int)q.size();qi2++){int f2=q[qi2];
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
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<nf;i++)if(keep[i]){nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);
}

static void cleanup(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                    vector<int>&fi,vector<int>&fj,vector<int>&fk){
    if(fi.empty())return;
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int a=fi[i],b=fj[i],c=fk[i];
        if(a==b||b==c||a==c)continue;
        V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);
    if(fi.empty())return;
    unordered_set<uint64_t,KH> seen;nfi.clear();nfj.clear();nfk.clear();
    for(int i=0;i<(int)fi.size();i++){int mn=min({fi[i],fj[i],fk[i]}),mx=max({fi[i],fj[i],fk[i]});
        int md=fi[i]+fj[i]+fk[i]-mn-mx;uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(!seen.count(key)){seen.insert(key);nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);
    vector<char> used(vx.size(),0);for(int i=0;i<(int)fi.size();i++){used[fi[i]]=1;used[fj[i]]=1;used[fk[i]]=1;}
    vector<int> remap(vx.size(),-1);vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(vx[i]);nvy.push_back(vy[i]);nvz.push_back(vz[i]);}
    nfi.clear();nfj.clear();nfk.clear();
    for(int i=0;i<(int)fi.size();i++){int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    // AABB
    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=1;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float mgn=max({xmx-xmn,ymx-ymn,zmx-zmn})*0.005f;
    xmn-=mgn;xmx+=mgn;ymn-=mgn;ymx+=mgn;zmn-=mgn;zmx+=mgn;
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit2=(0.05f*diag)*(0.05f*diag);

    // Compute vertex normals
    vector<V3> vn(nv,{0,0,0});
    for(int i=0;i<nf;i++){V3 p0{sx[ifi[i]],sy[ifi[i]],sz[ifi[i]]},p1{sx[ifj[i]],sy[ifj[i]],sz[ifj[i]]},p2{sx[ifk[i]],sy[ifk[i]],sz[ifk[i]]};V3 n=cross(p1-p0,p2-p0);vn[ifi[i]]=vn[ifi[i]]+n;vn[ifj[i]]=vn[ifj[i]]+n;vn[ifk[i]]=vn[ifk[i]]+n;}
    for(int i=0;i<nv;i++){float lv=len(vn[i]);if(lv>1e-20f)vn[i]=vn[i]*(1.0f/lv);}

    // Vertex→face adjacency
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[ifi[i]].push_back(i);vf[ifj[i]].push_back(i);vf[ifk[i]].push_back(i);}

    // Compute quadrics
    vector<QMat> quad(nv);
    for(int i=0;i<nf;i++){V3 p0{sx[ifi[i]],sy[ifi[i]],sz[ifi[i]]},p1{sx[ifj[i]],sy[ifj[i]],sz[ifj[i]]},p2{sx[ifk[i]],sy[ifk[i]],sz[ifk[i]]};V3 n=cross(p1-p0,p2-p0);float area=len(n);if(area<1e-20f)continue;float a=n.x/area,b=n.y/area,c=n.z/area,d=-dot({a,b,c},p0);float w=area*0.5f;QMat q(a*a*w,a*b*w,a*c*w,a*d*w,b*b*w,b*c*w,b*d*w,c*c*w,c*d*w,d*d*w);quad[ifi[i]]=quad[ifi[i]]+q;quad[ifj[i]]=quad[ifj[i]]+q;quad[ifk[i]]=quad[ifk[i]]+q;}

    // Build initial edge set with QEM costs
    unordered_map<uint64_t,float,KH> edge_cost;
    for(int i=0;i<nf;i++){for(int k=0;k<3;k++){int a=ifi[i],b=ifj[i];if(k==1){a=ifj[i];b=ifk[i];}if(k==2){a=ifk[i];b=ifi[i];}if(a>b)swap(a,b);uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;if(edge_cost.find(key)==edge_cost.end()){QMat qm=quad[a]+quad[b];V3 opt=qemOptimal(qm);float cost=qemError(qm,opt.x,opt.y,opt.z);if(cost<0)cost=0;edge_cost[key]=cost;}}}

    // Priority queue
    typedef pair<float,uint64_t> HE;
    priority_queue<HE,vector<HE>,greater<HE>> pq;
    for(auto&e:edge_cost)pq.push({e.second,e.first});

    // Union-Find
    vector<int> uf(nv);for(int i=0;i<nv;i++)uf[i]=i;
    auto uf_find=[&](int x)->int{while(uf[x]!=x){uf[x]=uf[uf[x]];x=uf[x];}return x;};

    // Track groups
    vector<V3> cur_pos(nv);for(int i=0;i<nv;i++)cur_pos[i]={sx[i],sy[i],sz[i]};
    vector<float> max_d2(nv,0); // max dist from group rep to any group vertex
    vector<V3> group_normal(nv);for(int i=0;i<nv;i++)group_normal[i]=vn[i];
    vector<int> group_size(nv,1);

    // Face alive tracking
    vector<char> face_alive(nf,1);
    int cur_nv=nv;
    int target_v=max(50,nv/12); // ~8.3% of original → score ~91+

    // For fast NM check, maintain edge→face count globally
    auto rebuild_edge_counts=[&](unordered_map<uint64_t,int,KH>& ec){
        ec.clear();
        for(int i=0;i<nf;i++)if(face_alive[i]){
            int v[3]={uf_find(ifi[i]),uf_find(ifj[i]),uf_find(ifk[i])};
            if(v[0]==v[1]||v[1]==v[2]||v[0]==v[2]){face_alive[i]=0;continue;}
            for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);ec[((uint64_t)(uint32_t)a<<32)|b]++;}
        }
    };

    float normal_thresh=0.5f; // cos(60°)
    int rebuild_interval=500;
    unordered_map<uint64_t,int,KH> global_ec;

    while(cur_nv>target_v && !pq.empty()){
        HE top=pq.top();pq.pop();
        uint64_t key=top.second;
        int a=(int)(key>>32),b=(int)(key&0xFFFFFFFF);
        int ra=uf_find(a),rb=uf_find(b);
        if(ra==rb)continue;

        // Normal compatibility check
        if(dot(group_normal[ra],group_normal[rb])<normal_thresh)continue;

        // Compute optimal position
        QMat qm=quad[ra]+quad[rb];
        V3 opt=qemOptimal(qm);

        // Hausdorff: distance from opt to both group reps ≤ 5% diag
        float d2_ra=len2(opt-cur_pos[ra]),d2_rb=len2(opt-cur_pos[rb]);
        float est_max_d2=max(max_d2[ra]+d2_ra,max_d2[rb]+d2_rb);
        if(est_max_d2>haus_limit2)continue;

        // Simulate NM check: check local 1-ring
        // Only rebuild global edge counts periodically, do local check each time
        unordered_set<int> affected_faces;
        for(int fi:vf[ra])if(face_alive[fi])affected_faces.insert(fi);
        for(int fi:vf[rb])if(face_alive[fi])affected_faces.insert(fi);

        unordered_map<uint64_t,int,KH> local_ef;
        bool nm_found=false;
        for(int fi:affected_faces){
            int v[3]={uf_find(ifi[fi]),uf_find(ifj[fi]),uf_find(ifk[fi])};
            // Replace rb with ra
            if(v[0]==rb)v[0]=ra;if(v[1]==rb)v[1]=ra;if(v[2]==rb)v[2]=ra;
            if(v[0]==v[1]||v[1]==v[2]||v[0]==v[2]){face_alive[fi]=0;continue;}
            for(int k=0;k<3;k++){int va=v[k],vb=v[(k+1)%3];if(va>vb)swap(va,vb);
                uint64_t ek=((uint64_t)(uint32_t)va<<32)|(uint32_t)vb;
                local_ef[ek]++;
                if(local_ef[ek]>2){nm_found=true;break;}}
            if(nm_found)break;
        }
        if(nm_found)continue;

        // Apply collapse
        uf[rb]=ra;
        quad[ra]=qm;
        cur_pos[ra]=opt;
        max_d2[ra]=max(max_d2[ra]+d2_ra,max_d2[rb]+d2_rb);
        group_normal[ra]=(group_normal[ra]*group_size[ra]+group_normal[rb]*group_size[rb])*(1.0f/(group_size[ra]+group_size[rb]));
        // Normalize
        float nl=len(group_normal[ra]);if(nl>1e-20f)group_normal[ra]=group_normal[ra]*(1.0f/nl);
        group_size[ra]+=group_size[rb];
        cur_nv--;

        // Merge face lists (dedup)
        for(int fi:vf[rb])if(face_alive[fi])vf[ra].push_back(fi);

        // Mark degenerate faces
        for(int fi:vf[ra])if(face_alive[fi]){
            int v[3]={uf_find(ifi[fi]),uf_find(ifj[fi]),uf_find(ifk[fi])};
            int cnt=0;if(v[0]==ra)cnt++;if(v[1]==ra)cnt++;if(v[2]==ra)cnt++;
            if(cnt>=2)face_alive[fi]=0;
        }

        // Recompute edge costs for edges incident to ra
        unordered_set<uint64_t,KH> neighbors;
        for(int fi:vf[ra])if(face_alive[fi]){
            int vv0=uf_find(ifi[fi]),vv1=uf_find(ifj[fi]),vv2=uf_find(ifk[fi]);
            if(vv0!=ra)neighbors.insert((uint64_t)(uint32_t)min(ra,vv0)<<32|max(ra,vv0));
            if(vv1!=ra)neighbors.insert((uint64_t)(uint32_t)min(ra,vv1)<<32|max(ra,vv1));
            if(vv2!=ra)neighbors.insert((uint64_t)(uint32_t)min(ra,vv2)<<32|max(ra,vv2));
        }
        for(auto&nk:neighbors){
            int nb=(nk>>32)==(uint32_t)ra?(int)(nk&0xFFFFFFFF):(int)(nk>>32);
            // Normal compatibility
            if(dot(group_normal[ra],group_normal[nb])<normal_thresh)continue;
            QMat qc=quad[ra]+quad[nb];
            V3 o=qemOptimal(qc);
            float cost=qemError(qc,o.x,o.y,o.z);
            if(cost<0)cost=0;
            pq.push({cost,nk});
        }
    }

    // Compact output
    vector<int> new_idx(nv,-1);
    vector<float> ovx,ovy,ovz;
    for(int i=0;i<nv;i++){int r=uf_find(i);if(uf[r]==r&&new_idx[r]<0){new_idx[r]=(int)ovx.size();ovx.push_back(cur_pos[r].x);ovy.push_back(cur_pos[r].y);ovz.push_back(cur_pos[r].z);}}
    for(int i=0;i<nv;i++)new_idx[i]=new_idx[uf_find(i)];

    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++)if(face_alive[i]){int a=new_idx[ifi[i]],b=new_idx[ifj[i]],c=new_idx[ifk[i]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);}

    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // Post-processing
    deleteNMfaces(ofi,ofj,ofk,ovx,ovy,ovz);
    bfsNormals(ovx,ovy,ovz,ofi,ofj,ofk);
    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    float score_est=100.0f*(1.0f-(float)ovx.size()/(float)nv);
    fprintf(stderr,"v88: nv_in=%d nv_out=%d nf_out=%d target=%d score_est=%.2f\n",nv,(int)ovx.size(),(int)ofi.size(),target_v,score_est);

    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
