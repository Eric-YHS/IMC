// IMC 2026 v151 - Edge collapse WITHOUT link condition + non-manifold repair
// Strategy: allow all edge collapses, use vertex-displacement for Hausdorff,
// then repair non-manifold edges by keeping only 2 best faces per edge.
// Hypothesis: link condition is THE bottleneck at 39.46; removing it
// allows more collapses within UF components without increasing max_d.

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
    for(int i=0;i<nv;++i){while(*p&&*p<=' ')++p;++p;vx[i]=strtof(p,&p);vy[i]=strtof(p,&p);vz[i]=strtof(p,&p);}
    for(int i=0;i<nf;++i){while(*p&&*p<=' ')++p;++p;fi[i]=(int)strtol(p,&p,10)-1;fj[i]=(int)strtol(p,&p,10)-1;fk[i]=(int)strtol(p,&p,10)-1;}
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit2=(0.049f*diag)*(0.049f*diag);
    int target_nv=max(100,nv/20);
    fprintf(stderr,"v151: nv=%d nf=%d diag=%.3f target=%d (no LC + repair)\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    vector<float> orig_x(vx),orig_y(vy),orig_z(vz);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // Vertex-to-face adjacency
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;

    struct Edge{float cost;int a;int b;};
    vector<Edge> edges;
    unordered_set<uint64_t,KH> edge_set;
    for(int i=0;i<nf;i++){
        for(int k=0;k<3;k++){
            int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}
            if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|b;
            if(edge_set.count(key))continue;edge_set.insert(key);
            edges.push_back({len2(V3{vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});
        }
    }
    sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

    int ei=0,stale=0,success=0,haus_rej=0,repairs=0;

    // Lambda: repair non-manifold edges in vf[keep]
    // For each edge with >2 incident faces, keep only 2 faces with largest area
    auto repair_vertex=[&](int keep){
        // Count faces per edge incident to 'keep'
        unordered_map<uint64_t,vector<int>> edge_faces;
        for(int fid:vf[keep]){
            if(!f_alive[fid])continue;
            int a=fi[fid],b=fj[fid],c=fk[fid];
            // Three edges
            int e1a=a,e1b=b;if(e1a>e1b)swap(e1a,e1b);
            uint64_t k1=((uint64_t)(uint32_t)e1a<<32)|e1b;
            edge_faces[k1].push_back(fid);
            int e2a=b,e2b=c;if(e2a>e2b)swap(e2a,e2b);
            uint64_t k2=((uint64_t)(uint32_t)e2a<<32)|e2b;
            edge_faces[k2].push_back(fid);
            int e3a=c,e3b=a;if(e3a>e3b)swap(e3a,e3b);
            uint64_t k3=((uint64_t)(uint32_t)e3a<<32)|e3b;
            edge_faces[k3].push_back(fid);
        }
        int killed=0;
        for(auto&p:edge_faces){
            if(p.second.size()<=2)continue;
            // Keep 2 faces with largest area
            vector<pair<float,int>> areas;
            for(int fid:p.second){
                V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},
                   p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},
                   p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
                float a=len2(cross(p1-p0,p2-p0));
                areas.push_back({a,fid});
            }
            sort(areas.begin(),areas.end(),[](const auto&x,const auto&y){return x.first>y.first;});
            for(int i=2;i<(int)areas.size();i++){
                f_alive[areas[i].second]=0;
                killed++;
            }
        }
        if(killed>0){
            // Clean vf[keep]
            vector<int> clean;
            for(int fid:vf[keep])if(f_alive[fid])clean.push_back(fid);
            vf[keep].swap(clean);
            repairs++;
        }
    };

    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>200000)break;continue;}

        // NO link condition check! Just collapse.

        // Vertex-displacement Hausdorff check
        int keep=e.a,rem=e.b;
        float midx=0.5f*(vx[keep]+vx[rem]);
        float midy=0.5f*(vy[keep]+vy[rem]);
        float midz=0.5f*(vz[keep]+vz[rem]);
        float dx=midx-orig_x[keep],dy=midy-orig_y[keep],dz=midz-orig_z[keep];
        if(dx*dx+dy*dy+dz*dz>haus_limit2){
            // Also check against orig[rem] if it's closer
            float dx2=midx-orig_x[rem],dy2=midy-orig_y[rem],dz2=midz-orig_z[rem];
            if(dx2*dx2+dy2*dy2+dz2*dz2>haus_limit2){
                haus_rej++;stale++;if(stale>200000)break;continue;
            }
        }

        // COLLAPSE
        v_alive[rem]=0;
        vx[keep]=midx;vy[keep]=midy;vz[keep]=midz;

        for(int fid:vf[rem]){
            if(!f_alive[fid])continue;
            int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
            if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;
            if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;}
            else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;}
        }
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
        vector<int> clean;
        for(int fid:vf[keep])if(f_alive[fid]){
            V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},
               p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},
               p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
            if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;
            else clean.push_back(fid);
        }
        vf[keep].swap(clean);

        // Repair non-manifold edges
        repair_vertex(keep);

        cur_nv--;stale=0;success++;
        if(success%500==0)fprintf(stderr,"v151: nv=%d ok=%d h=%d rp=%d\n",cur_nv,success,haus_rej,repairs);
    }
    fprintf(stderr,"v151 FINAL: nv=%d/%d ok=%d h=%d rp=%d\n",cur_nv,nv,success,haus_rej,repairs);

    // Output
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
    unordered_set<uint64_t,KH> seen;
    vector<int> dfi,dfj,dfk;
    for(int i=0;i<(int)ofi.size();i++){
        int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]});
        int md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
        if(!seen.count(((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx))
            {seen.insert(((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx);dfi.push_back(ofi[i]);dfj.push_back(ofj[i]);dfk.push_back(ofk[i]);}
    }
    ofi.swap(dfi);ofj.swap(dfj);ofk.swap(dfk);
    vector<char> used(ovx.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> rmp(ovx.size(),-1);
    vector<float> fvx,fvy,fvz;
    for(int i=0;i<(int)ovx.size();i++)if(used[i]){rmp[i]=(int)fvx.size();fvx.push_back(ovx[i]);fvy.push_back(ovy[i]);fvz.push_back(ovz[i]);}
    vector<int> ffi,ffj,ffk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=rmp[ofi[i]],b=rmp[ofj[i]],c=rmp[ofk[i]];
        if(a<0||b<0||c<0)continue;
        ffi.push_back(a);ffj.push_back(b);ffk.push_back(c);
    }
    fprintf(stderr,"v151 output: nv=%d nf=%d\n",(int)fvx.size(),(int)ffi.size());
    if(ffi.size()<4||fvx.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(fvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)fvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)fvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",fvx[i],fvy[i],fvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
