// IMC 2026 v82 - QEM WITHOUT Link Condition on ORIGINAL mesh
// This bypasses the ~12% LC barrier entirely
// After QEM: NM face deletion, normal repair, cleanup
// Hausdorff: constrain vertex movement during collapse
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
#include <queue>
#include <functional>
using namespace std;

struct V3{float x,y,z;};
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V3 operator+(V3 a,V3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
inline V3 operator*(V3 a,float s){return {a.x*s,a.y*s,a.z*s};}
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

struct QMat{
    float a11,a12,a13,a14, a22,a23,a24, a33,a34, a44;
    QMat():a11(0),a12(0),a13(0),a14(0),a22(0),a23(0),a24(0),a33(0),a34(0),a44(0){}
    void add(float n1,float n2,float n3,float nd,float w){
        float w1=n1*w,w2=n2*w,w3=n3*w,wd=nd*w;
        a11+=w1*w1;a12+=w1*w2;a13+=w1*w3;a14+=w1*wd;
        a22+=w2*w2;a23+=w2*w3;a24+=w2*wd;
        a33+=w3*w3;a34+=w3*wd;a44+=wd*wd;
    }
    void addFrom(const QMat&o){a11+=o.a11;a12+=o.a12;a13+=o.a13;a14+=o.a14;a22+=o.a22;a23+=o.a23;a24+=o.a24;a33+=o.a33;a34+=o.a34;a44+=o.a44;}
    float eval(V3 v)const{
        return a11*v.x*v.x+2*a12*v.x*v.y+2*a13*v.x*v.z+2*a14*v.x + a22*v.y*v.y+2*a23*v.y*v.z+2*a24*v.y + a33*v.z*v.z+2*a34*v.z+a44;
    }
};

static V3 qemOptimal(const QMat&q){
    float det=q.a11*(q.a22*q.a33-q.a23*q.a23)-q.a12*(q.a12*q.a33-q.a13*q.a23)+q.a13*(q.a12*q.a23-q.a13*q.a22);
    if(fabsf(det)<1e-30f)return{0,0,0};
    float d1=-q.a14*(q.a22*q.a33-q.a23*q.a23)+q.a24*(q.a12*q.a33-q.a13*q.a23)-q.a34*(q.a12*q.a23-q.a13*q.a22);
    float d2=q.a11*(-q.a24*q.a33+q.a34*q.a23)-q.a12*(-q.a14*q.a33+q.a34*q.a13)+q.a13*(-q.a14*q.a23+q.a24*q.a13);
    float d3=q.a11*(q.a22*(-q.a34)+q.a23*q.a24)-q.a12*(q.a12*(-q.a34)+q.a13*q.a24)+q.a13*(q.a12*q.a23-q.a13*q.a22);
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

struct KH{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};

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

// NO-LC QEM: collapse edges purely by quadric error, no topology checks
static void qemNoLC(
    const float*sx,const float*sy,const float*sz,
    const int*ifi,const int*ifj,const int*ifk,
    int nv,int nf,
    vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
    vector<int>&ofi,vector<int>&ofj,vector<int>&ofk,
    float hausdorff_limit)
{
    // Copy to working arrays
    ovx.assign(sx,sx+nv);ovy.assign(sy,sy+nv);ovz.assign(sz,sz+nv);
    ofi.assign(ifi,ifi+nf);ofj.assign(ifj,ifj+nf);ofk.assign(ifk,ifk+nf);

    int no=nv,mo=nf;

    // Build vertex-to-face adjacency
    vector<vector<int>> vf(no);
    for(int i=0;i<mo;i++){vf[ofi[i]].push_back(i);vf[ofj[i]].push_back(i);vf[ofk[i]].push_back(i);}

    // Compute quadrics
    vector<QMat> quadrics(no);
    for(int i=0;i<mo;i++){
        V3 p0{ovx[ofi[i]],ovy[ofi[i]],ovz[ofi[i]]},p1{ovx[ofj[i]],ovy[ofj[i]],ovz[ofj[i]]},p2{ovx[ofk[i]],ovy[ofk[i]],ovz[ofk[i]]};
        V3 n=cross(p1-p0,p2-p0);float area2=len2(n);if(area2<1e-30f)continue;
        float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
        float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
        quadrics[ofi[i]].add(nx,ny,nz,nd,w);quadrics[ofj[i]].add(nx,ny,nz,nd,w);quadrics[ofk[i]].add(nx,ny,nz,nd,w);
    }

    // Union-find for collapse tracking
    vector<int> parent(no);for(int i=0;i<no;i++)parent[i]=i;
    function<int(int)> find=[&](int x)->int{return parent[x]==x?x:parent[x]=find(parent[x]);};

    // Track original positions for Hausdorff constraint
    vector<V3> orig_pos(no);
    for(int i=0;i<no;i++)orig_pos[i]={ovx[i],ovy[i],ovz[i]};

    // Edge heap
    struct EC{float cost;int a,b;V3 opt;};
    auto cmp=[](const EC&x,const EC&y){return x.cost>y.cost;};
    priority_queue<EC,vector<EC>,decltype(cmp)> heap(cmp);
    unordered_set<uint64_t,KH> in_heap;

    // Build edge set from faces
    for(int i=0;i<mo;i++){
        int v[3]={ofi[i],ofj[i],ofk[i]};
        for(int k=0;k<3;k++){
            int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
            if(in_heap.count(key))continue;in_heap.insert(key);
            QMat combined;combined.addFrom(quadrics[a]);combined.addFrom(quadrics[b]);
            V3 opt=qemOptimal(combined);
            float cost=combined.eval(opt);
            heap.push({cost,a,b,opt});
        }
    }

    vector<char> alive(no,1);
    int current=no, target=max(100,no/20); // Target: 5% of original (95% compression)
    int max_collapse=no*2;

    float hl2=hausdorff_limit*hausdorff_limit;

    for(int iter=0;iter<max_collapse&&current>target&&!heap.empty();iter++){
        EC ec=heap.top();heap.pop();
        int ra=find(ec.a),rb=find(ec.b);
        if(!alive[ra]||!alive[rb]||ra==rb)continue;

        // Hausdorff constraint: new position must be within hl of ALL original vertices
        // associated with ra and rb. We track orig_pos only for ra's group.
        // Simplified: check distance to ra's and rb's original positions
        V3 use_pos=ec.opt;
        float d2a=len2(use_pos-orig_pos[ra]),d2b=len2(use_pos-orig_pos[rb]);
        if(d2a>hl2||d2b>hl2){
            // Try midpoint
            V3 mid={(ovx[ra]+ovx[rb])*0.5f,(ovy[ra]+ovy[rb])*0.5f,(ovz[ra]+ovz[rb])*0.5f};
            float md2a=len2(mid-orig_pos[ra]),md2b=len2(mid-orig_pos[rb]);
            if(md2a<=hl2&&md2b<=hl2){use_pos=mid;}
            else{
                // Try keeping ra's position
                if(len2(V3{ovx[ra],ovy[ra],ovz[ra]}-orig_pos[rb])<=hl2)use_pos={ovx[ra],ovy[ra],ovz[ra]};
                else if(len2(V3{ovx[rb],ovy[rb],ovz[rb]}-orig_pos[ra])<=hl2)use_pos={ovx[rb],ovy[rb],ovz[rb]};
                else continue; // Can't collapse within Hausdorff
            }
        }

        // Execute collapse: merge rb into ra
        ovx[ra]=use_pos.x;ovy[ra]=use_pos.y;ovz[ra]=use_pos.z;
        quadrics[ra].addFrom(quadrics[rb]);
        parent[rb]=ra;alive[rb]=0;current--;

        // Push new edges: for each face that contains rb, check other vertices
        for(int fi:vf[rb]){
            int va=ofi[fi],vb=ofj[fi],vc=ofk[fi];
            if(va==rb)va=ra;if(vb==rb)vb=ra;if(vc==rb)vc=ra;
            // Add this face to ra's list
            if(va==ra&&vb!=ra&&vc!=ra&&vb!=vc){
                // Replace rb with ra in the face
                if(ofi[fi]==rb)ofi[fi]=ra;if(ofj[fi]==rb)ofj[fi]=ra;if(ofk[fi]==rb)ofk[fi]=ra;
                bool found=false;for(int f:vf[ra])if(f==fi){found=true;break;}
                if(!found)vf[ra].push_back(fi);
            }
            // Push edges from ra to other vertices in this face
            int others[2];
            int oc=0;
            if(va!=ra)others[oc++]=va;
            if(vb!=ra)others[oc++]=vb;
            if(vc!=ra&&oc<2)others[oc++]=vc;
            for(int o=0;o<oc;o++){
                int nra=find(others[o]);
                if(!alive[nra]||nra==ra)continue;
                int mn=min(ra,nra),mx=max(ra,nra);
                uint64_t key=((uint64_t)(uint32_t)mn<<32)|mx;
                if(in_heap.count(key))continue;in_heap.insert(key);
                QMat combined;combined.addFrom(quadrics[ra]);combined.addFrom(quadrics[nra]);
                V3 opt=qemOptimal(combined);
                float cost=combined.eval(opt);
                heap.push({cost,ra,nra,opt});
            }
        }
        vf[rb].clear();
    }

    // Compact vertices
    vector<int> remap(no,-1);
    vector<float> nvx,nvy,nvz;
    for(int i=0;i<no;i++){
        int r=find(i);
        if(alive[r]&&r==i){remap[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
    }
    for(int i=0;i<no;i++){int r=find(i);if(!alive[r]||r!=i)remap[i]=remap[find(i)];}

    // Remap faces, filter degenerates
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        V3 p0{nvx[a],nvy[a],nvz[a]},p1{nvx[b],nvy[b],nvz[b]},p2{nvx[c],nvy[c],nvz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
    }
    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);
    ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    // Compute AABB and Hausdorff limit
    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=1;i<nv;i++){
        if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];
        if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];
        if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];
    }
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float hausdorff_limit=diag*0.05f; // 5% AABB diagonal

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;

    qemNoLC(sx,sy,sz,ifi,ifj,ifk,nv,nf,ovx,ovy,ovz,ofi,ofj,ofk,hausdorff_limit);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    deleteNMfaces(ofi,ofj,ofk,ovx,ovy,ovz);
    bfsNormals(ovx,ovy,ovz,ofi,ofj,ofk);
    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    fprintf(stderr,"v82: input %d/%d -> QEM -> %d/%d\n",nv,nf,(int)ovx.size(),(int)ofi.size());

    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
