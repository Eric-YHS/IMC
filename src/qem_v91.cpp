// IMC 2026 v91 - G=20 Clustering + Aggressive Edge Collapse
// After clustering to 8000 vertices, collapse edges aggressively
// Use only Hausdorff constraint, NO link condition, NO NM check
// Post-collapse cleanup handles topology issues
// Target: collapse to ~2000 vertices (4:1 from 8000)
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
    int nf=(int)fi.size();if(nf==0)return;
    unordered_map<uint64_t,vector<int>,KH> ef;
    for(int i=0;i<nf;i++){int a=fi[i],b=fj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fj[i];b=fk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fk[i];b=fi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);}
    vector<vector<int>> adj(nf),adj_dir(nf);
    for(int i=0;i<nf;i++){for(int k=0;k<3;k++){int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}int mn=min(a,b),mx=max(a,b);auto it=ef.find(((uint64_t)(uint32_t)mn<<32)|mx);int nb=-1;if(it!=ef.end()){for(int fid:it->second)if(fid!=i){nb=fid;break;}}adj[i].push_back(nb);if(nb>=0){int nv0=fi[nb],nv1=fj[nb],nv2=fk[nb];int na=nv0,nb2=nv1;if(k==1){na=nv1;nb2=nv2;}if(k==2){na=nv2;nb2=nv0;}if((na==a&&nb2==b)||(na==b&&nb2==a))adj_dir[i].push_back((na==a&&nb2==b)?1:-1);else adj_dir[i].push_back(0);}else adj_dir[i].push_back(0);}}
    vector<char> vis(nf,0);vector<int> q;q.reserve(nf);
    float best_z=-1e38f;int seed=-1;
    for(int i=0;i<nf;i++){float cz=(vz[fi[i]]+vz[fj[i]]+vz[fk[i]])/3.0f;if(cz>best_z){best_z=cz;seed=i;}}
    if(seed>=0){vis[seed]=1;q.push_back(seed);
        V3 v0{vx[fi[seed]],vy[fi[seed]],vz[fi[seed]]},v1{vx[fj[seed]],vy[fj[seed]],vz[fj[seed]]},v2{vx[fk[seed]],vy[fk[seed]],vz[fk[seed]]};
        if(cross(v1-v0,v2-v0).z<0){swap(fj[seed],fk[seed]);}}
    for(int qi=0;qi<(int)q.size();qi++){int f=q[qi];
        for(int k=0;k<3;k++){int nb=adj[f][k];if(nb<0||vis[nb])continue;vis[nb]=1;q.push_back(nb);
            if(adj_dir[f][k]==1){swap(fj[nb],fk[nb]);}}}
    float cx=0,cy=0,cz=0;for(int i=0;i<(int)vx.size();i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}cx/=vx.size();cy/=vx.size();cz/=vx.size();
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
    for(int i=0;i<nf;i++){int a=fi[i],b=fj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fj[i];b=fk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=fk[i];b=fi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);}
    vector<char> keep(nf,1);
    for(int iter=0;iter<5;iter++){ef.clear();
        for(int i=0;i<nf;i++)if(keep[i]){int a=fi[i],b=fj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
            a=fj[i];b=fk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
            a=fk[i];b=fi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);}
        bool changed=false;
        for(auto&kv:ef){if(kv.second.size()<=2)continue;vector<pair<float,int>> rk;
            for(int fid:kv.second){V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};rk.emplace_back(-len2(cross(p1-p0,p2-p0)),fid);}
            sort(rk.begin(),rk.end());for(int k=2;k<(int)rk.size();k++){keep[rk[k].second]=0;changed=true;}}
        if(!changed)break;}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<nf;i++)if(keep[i]){nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);
}

static void cleanup(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                    vector<int>&fi,vector<int>&fj,vector<int>&fk){
    if(fi.empty())return;
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int a=fi[i],b=fj[i],c=fk[i];if(a==b||b==c||a==c)continue;
        V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);if(fi.empty())return;
    unordered_set<uint64_t,KH> seen;nfi.clear();nfj.clear();nfk.clear();
    for(int i=0;i<(int)fi.size();i++){int mn=min({fi[i],fj[i],fk[i]}),mx=max({fi[i],fj[i],fk[i]});int md=fi[i]+fj[i]+fk[i]-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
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

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=1;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float mgn=max({xmx-xmn,ymx-ymn,zmx-zmn})*0.005f;
    xmn-=mgn;xmx+=mgn;ymn-=mgn;ymx+=mgn;zmn-=mgn;zmx+=mgn;
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));

    // === Stage 1: G=20 clustering (fast, reliable) ===
    int G=20;
    float csx=(xmx-xmn)/G,csy=(ymx-ymn)/G,csz=(zmx-zmn)/G;
    float icx=1.0f/csx,icy=1.0f/csy,icz=1.0f/csz;
    unordered_map<uint64_t,vector<int>,KH> cell_verts;
    for(int i=0;i<nv;i++){int cx=(int)((sx[i]-xmn)*icx);if(cx>=G)cx=G-1;if(cx<0)cx=0;
        int cy=(int)((sy[i]-ymn)*icy);if(cy>=G)cy=G-1;if(cy<0)cy=0;
        int cz=(int)((sz[i]-zmn)*icz);if(cz>=G)cz=G-1;if(cz<0)cz=0;
        cell_verts[((uint64_t)(uint32_t)cx<<40)|((uint64_t)(uint32_t)cy<<20)|(uint32_t)cz].push_back(i);}
    vector<int> rep(nv,-1);
    vector<float> ovx,ovy,ovz;
    for(auto&kv:cell_verts){float cx_c=xmn+(float)(kv.first>>40)*csx+csx*0.5f,cy_c=ymn+(float)((kv.first>>20)&0xFFFFF)*csy+csy*0.5f,cz_c=zmn+(float)(kv.first&0xFFFFF)*csz+csz*0.5f;
        int best=-1;float best_d2=1e38f;for(int vi:kv.second){float d2=(sx[vi]-cx_c)*(sx[vi]-cx_c)+(sy[vi]-cy_c)*(sy[vi]-cy_c)+(sz[vi]-cz_c)*(sz[vi]-cz_c);if(d2<best_d2){best_d2=d2;best=vi;}}
        if(best<0)continue;int oi=(int)ovx.size();ovx.push_back(sx[best]);ovy.push_back(sy[best]);ovz.push_back(sz[best]);
        for(int vi:kv.second)rep[vi]=oi;}
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++){int a=rep[ifi[i]],b=rep[ifj[i]],c=rep[ifk[i]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);}
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    int nv1=(int)ovx.size(),nf1=(int)ofi.size();

    // === Stage 2: Edge-length-ordered merge on clustered mesh ===
    // Build edge set, merge shortest edges first
    // Constraint: vertex displacement ≤ 5% diag (Hausdorff)
    unordered_map<uint64_t,float,KH> edge_len;
    for(int i=0;i<nf1;i++){for(int k=0;k<3;k++){int a=ofi[i],b=ofj[i];if(k==1){a=ofj[i];b=ofk[i];}if(k==2){a=ofk[i];b=ofi[i];}
        if(a>b)swap(a,b);uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
        if(edge_len.find(key)==edge_len.end()){float d2=len2(V3{ovx[a]-ovx[b],ovy[a]-ovy[b],ovz[a]-ovz[b]});edge_len[key]=d2;}}}

    // Sort edges by length
    typedef pair<uint64_t,float> EP;
    vector<EP> edges;for(auto&e:edge_len)edges.push_back({e.first,e.second});
    sort(edges.begin(),edges.end(),[](const EP&x,const EP&y){return x.second<y.second;});

    // Union-Find with Hausdorff tracking
    vector<int> parent(nv1);for(int i=0;i<nv1;i++)parent[i]=i;
    auto find=[&](int x)->int{while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}return x;};
    vector<V3> pos(nv1);for(int i=0;i<nv1;i++)pos[i]={ovx[i],ovy[i],ovz[i]};
    vector<float> max_d2(nv1,0); // max squared distance from rep position to any group member

    float haus_limit2=(0.045f*diag)*(0.045f*diag); // 4.5% (slightly below 5% for safety)

    for(auto&e:edges){
        uint64_t key=e.first;
        int a=(int)(key>>32),b=(int)(key&0xFFFFFFFF);
        int ra=find(a),rb=find(b);
        if(ra==rb)continue;

        // Target position: midpoint
        V3 mid=pos[ra]+pos[rb];mid.x*=0.5f;mid.y*=0.5f;mid.z*=0.5f;

        // Check Hausdorff: distance from mid to any group member ≤ threshold
        float d2_ra=len2(mid-pos[ra]),d2_rb=len2(mid-pos[rb]);
        float new_max_d2=max(max_d2[ra]+d2_ra,max_d2[rb]+d2_rb);
        if(new_max_d2>haus_limit2)continue;

        // Merge rb into ra
        parent[rb]=ra;
        pos[ra]=mid;
        max_d2[ra]=new_max_d2;
    }

    // Compact
    vector<int> new_idx(nv1,-1);
    vector<float> nvx,nvy,nvz;
    for(int i=0;i<nv1;i++){int r=find(i);if(parent[r]==r&&new_idx[r]<0){new_idx[r]=(int)nvx.size();nvx.push_back(pos[r].x);nvy.push_back(pos[r].y);nvz.push_back(pos[r].z);}}
    for(int i=0;i<nv1;i++){int r=find(i);new_idx[i]=new_idx[r];}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<nf1;i++){int a=new_idx[ofi[i]],b=new_idx[ofj[i]],c=new_idx[ofk[i]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}

    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);
    ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);

    // Post-processing
    deleteNMfaces(ofi,ofj,ofk,ovx,ovy,ovz);
    bfsNormals(ovx,ovy,ovz,ofi,ofj,ofk);
    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    float score_est=100.0f*(1.0f-(float)ovx.size()/(float)nv);
    fprintf(stderr,"v91: nv_in=%d nv_out=%d nf_out=%d (cluster=%d merge=%d) score_est=%.2f\n",
            nv,(int)ovx.size(),(int)ofi.size(),nv1,nv1-(int)ovx.size(),score_est);

    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
