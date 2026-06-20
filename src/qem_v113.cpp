// IMC 2026 v113 - v104 (edge-length sort) + ONE edge rebuild after exhaustion
// After the first pass exhausts all edges, rebuild edge list from current
// mesh state and do a second pass. Just 2 passes — simple and safe.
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
    float haus_limit2=(0.049f*diag)*(0.049f*diag);

    int target_nv=max(100,nv/20);
    fprintf(stderr,"v113: nv=%d nf=%d diag=%.3f target=%d\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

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
        a=uf_find(a);b=uf_find(b);
        if(a==b)return;
        if(a<b)swap(a,b);
        parent[a]=b;
        max_d2[b]=nd2;
        rep_pos[b]=rpos;
    };

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;
    int total=0;

    // === PASS 1: Original edge list (like v104) ===
    {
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
                float elen2=len2({vb.x-va.x,vb.y-va.y,vb.z-va.z});
                edges.push_back({elen2,a,b});
            }
        }
        sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

        int ei=0,stale=0,pass_nv=cur_nv;
        while(cur_nv>target_nv && ei<(int)edges.size()){
            Edge&e=edges[ei++];
            if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>100000)break;continue;}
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
            float dA2=max_d2[ra],dB2=max_d2[rb];
            float dA=sqrtf(dA2),dB=sqrtf(dB2);
            V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
            float L2=len2(dir);
            if(L2<1e-20f){stale++;continue;}
            float L=sqrtf(L2);
            float t_opt=(dB-dA+L)/(2.0f*L);
            if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
            V3 new_pos={rA.x+t_opt*(rB.x-rA.x),rA.y+t_opt*(rB.y-rA.y),rA.z+t_opt*(rB.z-rA.z)};
            float ndA=dA+t_opt*L,ndB=dB+(1.0f-t_opt)*L;
            float nd2=max(ndA*ndA,ndB*ndB);
            if(nd2>haus_limit2){stale++;continue;}

            int keep=e.a,rem=e.b;
            v_alive[rem]=0;
            vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;
            for(int fid:vf[rem]){
                if(!f_alive[fid])continue;
                int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
                if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;
                if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;}
                else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;}
            }
            for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
            vector<int> clean_vf;
            for(int fid:vf[keep])if(f_alive[fid]){
                V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
                if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;else clean_vf.push_back(fid);
            }
            vf[keep].swap(clean_vf);
            uf_unite(keep,rem,nd2,new_pos);
            cur_nv--;stale=0;
        }
        int collapsed=pass_nv-cur_nv;
        total+=collapsed;
        fprintf(stderr,"v113: pass1 nv %d->%d collapsed=%d\n",pass_nv,cur_nv,collapsed);
    }

    // === PASS 2: Rebuild edges from CURRENT mesh ===
    if(cur_nv>target_nv){
        struct Edge{float cost;int a;int b;};
        vector<Edge> edges;
        unordered_set<uint64_t,KH> edge_set;
        for(int i=0;i<nf;i++){
            if(!f_alive[i])continue;
            int a=fi[i],b=fj[i],c=fk[i];
            if(!v_alive[a]||!v_alive[b]||!v_alive[c])continue;
            for(int k=0;k<3;k++){
                int u=a,v=b;if(k==1){u=b;v=c;}if(k==2){u=c;v=a;}
                if(u>v)swap(u,v);
                uint64_t key=((uint64_t)(uint32_t)u<<32)|v;
                if(edge_set.count(key))continue;
                edge_set.insert(key);
                V3 vu{vx[u],vy[u],vz[u]},vv{vx[v],vy[v],vz[v]};
                float elen2=len2({vv.x-vu.x,vv.y-vu.y,vv.z-vu.z});
                edges.push_back({elen2,u,v});
            }
        }
        sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});
        fprintf(stderr,"v113: pass2 edges=%d\n",(int)edges.size());

        int ei=0,stale=0,pass_nv=cur_nv;
        while(cur_nv>target_nv && ei<(int)edges.size()){
            Edge&e=edges[ei++];
            if(!v_alive[e.a]||!v_alive[e.b])continue;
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
            if(common.size()!=2){stale++;if(stale>50000)break;continue;}

            V3 rA=rep_pos[ra],rB=rep_pos[rb];
            float dA2=max_d2[ra],dB2=max_d2[rb];
            float dA=sqrtf(dA2),dB=sqrtf(dB2);
            V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
            float L2=len2(dir);
            if(L2<1e-20f){stale++;if(stale>50000)break;continue;}
            float L=sqrtf(L2);
            float t_opt=(dB-dA+L)/(2.0f*L);
            if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
            V3 new_pos={rA.x+t_opt*(rB.x-rA.x),rA.y+t_opt*(rB.y-rA.y),rA.z+t_opt*(rB.z-rA.z)};
            float ndA=dA+t_opt*L,ndB=dB+(1.0f-t_opt)*L;
            float nd2=max(ndA*ndA,ndB*ndB);
            if(nd2>haus_limit2){stale++;if(stale>50000)break;continue;}

            int keep=e.a,rem=e.b;
            v_alive[rem]=0;
            vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;
            for(int fid:vf[rem]){
                if(!f_alive[fid])continue;
                int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
                if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;
                if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;}
                else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;}
            }
            for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
            vector<int> clean_vf;
            for(int fid:vf[keep])if(f_alive[fid]){
                V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
                if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;else clean_vf.push_back(fid);
            }
            vf[keep].swap(clean_vf);
            uf_unite(keep,rem,nd2,new_pos);
            cur_nv--;stale=0;
        }
        int collapsed=pass_nv-cur_nv;
        total+=collapsed;
        fprintf(stderr,"v113: pass2 nv %d->%d collapsed=%d\n",pass_nv,cur_nv,collapsed);
    }

    fprintf(stderr,"v113: final nv=%d (from %d) total=%d\n",cur_nv,nv,total);

    // ---- Build output ----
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

    float score_est=100.0f*(1.0f-(float)ovx.size()/(float)nv);
    fprintf(stderr,"v113 output: nv=%d nf=%d score=%.2f\n",(int)ovx.size(),(int)ofi.size(),score_est);

    if(ofi.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
