// IMC 2026 v85 - Adaptive Grid Clustering
// Key insight: Hausdorff = perp displacement from vertex to cell rep along its normal
// For smooth surfaces, displacement is mostly tangential → coarse grid suffices
// Adaptive: try G=12,14,16,18,20, pick smallest G where max_perp_dist ≤ 0.05*diag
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

static void computeVertexNormals(vector<V3>&vn,
                                  const float*sx,const float*sy,const float*sz,
                                  const int*fi,const int*fj,const int*fk,int nv,int nf){
    vn.assign(nv,{0,0,0});
    for(int i=0;i<nf;i++){
        V3 p0{sx[fi[i]],sy[fi[i]],sz[fi[i]]},
           p1{sx[fj[i]],sy[fj[i]],sz[fj[i]]},
           p2{sx[fk[i]],sy[fk[i]],sz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);
        vn[fi[i]]=vn[fi[i]]+n;
        vn[fj[i]]=vn[fj[i]]+n;
        vn[fk[i]]=vn[fk[i]]+n;
    }
    for(int i=0;i<nv;i++){
        float lv=len(vn[i]);
        if(lv>1e-20f){vn[i]=vn[i]*(1.0f/lv);}
    }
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

// Cluster with given G
// Returns true if output has enough faces, fills output vectors
// Also returns max_perp_dist and max_total_dist (relative to diag)
static bool clusterWithG(int G,float xmn,float xmx,float ymn,float ymx,float zmn,float zmx,
                          const float*sx,const float*sy,const float*sz,
                          const int*ifi,const int*ifj,const int*ifk,
                          int nv,int nf,const vector<V3>&vn,
                          vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                          vector<int>&ofi,vector<int>&ofj,vector<int>&ofk,
                          float&max_perp_dist,float&max_total_dist){
    float csx=(xmx-xmn)/G,csy=(ymx-ymn)/G,csz=(zmx-zmn)/G;
    float icx=1.0f/csx,icy=1.0f/csy,icz=1.0f/csz;

    // Bin vertices into cells: key = (cx<<40)|(cy<<20)|cz
    unordered_map<uint64_t,vector<int>,KH> cell_verts;
    for(int i=0;i<nv;i++){
        int cx=(int)((sx[i]-xmn)*icx);
        int cy=(int)((sy[i]-ymn)*icy);
        int cz=(int)((sz[i]-zmn)*icz);
        if(cx>=G)cx=G-1;if(cy>=G)cy=G-1;if(cz>=G)cz=G-1;
        if(cx<0)cx=0;if(cy<0)cy=0;if(cz<0)cz=0;
        uint64_t key=((uint64_t)(uint32_t)cx<<40)|((uint64_t)(uint32_t)cy<<20)|(uint32_t)cz;
        cell_verts[key].push_back(i);
    }

    // Pick representative per cell: vertex closest to cell center
    vector<int> rep(nv,-1);
    ovx.clear();ovy.clear();ovz.clear();
    for(auto&kv:cell_verts){
        float cx_c=xmn+(float)(kv.first>>40)*csx+csx*0.5f;
        float cy_c=ymn+(float)((kv.first>>20)&0xFFFFF)*csy+csy*0.5f;
        float cz_c=zmn+(float)(kv.first&0xFFFFF)*csz+csz*0.5f;
        int best=-1;float best_d2=1e38f;
        for(int vi:kv.second){
            float d2=(sx[vi]-cx_c)*(sx[vi]-cx_c)+(sy[vi]-cy_c)*(sy[vi]-cy_c)+(sz[vi]-cz_c)*(sz[vi]-cz_c);
            if(d2<best_d2){best_d2=d2;best=vi;}
        }
        if(best<0)continue;
        int out_idx=(int)ovx.size();
        ovx.push_back(sx[best]);ovy.push_back(sy[best]);ovz.push_back(sz[best]);
        for(int vi:kv.second)rep[vi]=out_idx;
    }

    // Compute max_perp_dist and max_total_dist
    max_perp_dist=0;max_total_dist=0;
    for(int i=0;i<nv;i++){
        if(rep[i]<0)continue;
        V3 orig{sx[i],sy[i],sz[i]};
        V3 rpos{ovx[rep[i]],ovy[rep[i]],ovz[rep[i]]};
        V3 diff=orig-rpos;
        float total_d=len(diff);
        if(total_d>max_total_dist)max_total_dist=total_d;
        float perp_d=fabsf(dot(diff,vn[i]));
        if(perp_d>max_perp_dist)max_perp_dist=perp_d;
    }

    // Remap faces
    ofi.clear();ofj.clear();ofk.clear();
    for(int i=0;i<nf;i++){
        int a=rep[ifi[i]],b=rep[ifj[i]],c=rep[ifk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
    return ofi.size()>=4;
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    // Compute AABB
    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=1;i<nv;i++){
        if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];
        if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];
        if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];
    }
    float mgn=max({xmx-xmn,ymx-ymn,zmx-zmn})*0.005f;
    xmn-=mgn;xmx+=mgn;ymn-=mgn;ymx+=mgn;zmn-=mgn;zmx+=mgn;
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));

    // Vertex normals
    vector<V3> vn;
    computeVertexNormals(vn,sx,sy,sz,ifi,ifj,ifk,nv,nf);

    // Adaptive G: try G=12,14,15,16,18,20, pick smallest that passes
    // Pass criterion: max_perp_dist ≤ 0.05*diag
    vector<float> best_ovx,best_ovy,best_ovz;
    vector<int> best_ofi,best_ofj,best_ofk;
    float best_max_perp=0,best_max_total=0;
    int bestG=20;

    int Gs[]={12,14,15,16,18,20};
    for(int gi=0;gi<6;gi++){
        int G=Gs[gi];
        vector<float> ovx,ovy,ovz;
        vector<int> ofi,ofj,ofk;
        float mp,mt;
        if(!clusterWithG(G,xmn,xmx,ymn,ymx,zmn,zmx,sx,sy,sz,ifi,ifj,ifk,nv,nf,vn,
                          ovx,ovy,ovz,ofi,ofj,ofk,mp,mt))continue;
        if(mp<=0.05f*diag && ofi.size()>=4){
            bestG=G;best_max_perp=mp;best_max_total=mt;
            best_ovx.swap(ovx);best_ovy.swap(ovy);best_ovz.swap(ovz);
            best_ofi.swap(ofi);best_ofj.swap(ofj);best_ofk.swap(ofk);
            break;
        }
    }

    // Fallback to G=20
    if(best_ovx.empty()){
        bestG=20;
        clusterWithG(20,xmn,xmx,ymn,ymx,zmn,zmx,sx,sy,sz,ifi,ifj,ifk,nv,nf,vn,
                     best_ovx,best_ovy,best_ovz,best_ofi,best_ofj,best_ofk,
                     best_max_perp,best_max_total);
    }

    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    deleteNMfaces(best_ofi,best_ofj,best_ofk,best_ovx,best_ovy,best_ovz);
    bfsNormals(best_ovx,best_ovy,best_ovz,best_ofi,best_ofj,best_ofk);
    cleanup(best_ovx,best_ovy,best_ovz,best_ofi,best_ofj,best_ofk);

    float score_est=100.0f*(1.0f-(float)best_ovx.size()/(float)nv);
    fprintf(stderr,"v85: G=%d nv_in=%d nv_out=%d nf_out=%d max_perp=%.4f max_total=%.4f diag=%.4f score_est=%.2f\n",
            bestG,nv,(int)best_ovx.size(),(int)best_ofi.size(),
            best_max_perp/diag,best_max_total/diag,diag,score_est);

    if(best_ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(best_ovx.size()*40+best_ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)best_ovx.size(),(int)best_ofi.size());out.append(l,nn);
    for(int i=0;i<(int)best_ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",best_ovx[i],best_ovy[i],best_ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)best_ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",best_ofi[i]+1,best_ofj[i]+1,best_ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
