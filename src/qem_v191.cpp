// IMC 2026 v191 - HYBRID: v187 correct EC + v185 Fixed FFT
// - Edge collapse (v187): correct link condition + quadric cost sorting + optimal blend
// - Fixed FFT (v185): correct Hausdorff-guaranteed k-center vertex selection
// - Picks the valid result with fewer vertices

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

struct Mesh{
    vector<float> vx,vy,vz;
    vector<int> fi,fj,fk;
};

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

// ===== METHOD 1: Edge collapse (v187 - correct link condition) =====
Mesh edge_collapse(const vector<float>& vx_in,const vector<float>& vy_in,const vector<float>& vz_in,
                   const vector<int>& fi_in,const vector<int>& fj_in,const vector<int>& fk_in,
                   int nv,int nf,float haus_limit2,int target_nv){
    Mesh result;
    if(nv<=4){
        result.vx={0,1,0,0};result.vy={0,0,1,0};result.vz={0,0,0,1};
        result.fi={0,1,2};result.fj={0,3,1};result.fk={0,2,3};
        return result;
    }

    vector<float> vx=vx_in,vy=vy_in,vz=vz_in;
    vector<int> fi=fi_in,fj=fj_in,fk=fk_in;

    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    // Quadrics
    vector<Q> quad(nv);
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]},p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]},p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);
        float area2=len2(n);
        if(area2<1e-30f)continue;
        float il=1.0f/sqrtf(area2);
        Q q(n.x*il,n.y*il,n.z*il,-dot({n.x*il,n.y*il,n.z*il},p0));
        quad[fi[i]]=quad[fi[i]]+q;
        quad[fj[i]]=quad[fj[i]]+q;
        quad[fk[i]]=quad[fk[i]]+q;
    }

    // Union-Find with max_d2 and rep position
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

    // Build edges sorted by QEM cost (with length regularization)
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
            Q qa=quad[a],qb=quad[b];
            V3 mp={(va.x+vb.x)*0.5f,(va.y+vb.y)*0.5f,(va.z+vb.z)*0.5f};
            float qcost=qa.eval(mp)+qb.eval(mp);
            if(qcost<0)qcost=0;
            float cost=qcost*0.01f + elen2;
            edges.push_back({cost,a,b});
        }
    }
    sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;
    int ei=0,stale=0;
    const int MAX_STALE=200000;

    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>MAX_STALE)break;continue;}

        int ra=uf_find(e.a),rb=uf_find(e.b);
        if(ra==rb)continue;

        // ---- LINK CONDITION ----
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
        if(common.size()!=2)continue; // Strict link condition for manifoldness

        // ---- OPTIMAL BLEND POSITION ----
        V3 rA=rep_pos[ra],rB=rep_pos[rb];
        float dA2=max_d2[ra],dB2=max_d2[rb];
        float dA=sqrtf(dA2),dB=sqrtf(dB2);

        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};
        float L2=len2(dir);
        if(L2<1e-20f){stale++;continue;}
        float L=sqrtf(L2);

        float t_opt=(dB-dA+L)/(2.0f*L);
        if(t_opt<0)t_opt=0;
        if(t_opt>1)t_opt=1;

        V3 new_pos={rA.x+t_opt*(rB.x-rA.x),rA.y+t_opt*(rB.y-rA.y),rA.z+t_opt*(rB.z-rA.z)};

        float ndA=dA+t_opt*L,ndB=dB+(1.0f-t_opt)*L;
        float nd2=max(ndA*ndA,ndB*ndB);

        if(nd2>haus_limit2){stale++;continue;}

        // ---- COLLAPSE ----
        int keep=e.a,rem=e.b;
        v_alive[rem]=0;
        vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;
        quad[keep]=quad[keep]+quad[rem];

        int dead=0;
        for(int fid:vf[rem]){
            if(!f_alive[fid])continue;
            int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
            if(fa==rem)fa=keep;
            if(fb==rem)fb=keep;
            if(fc==rem)fc=keep;
            if(fa==fb||fb==fc||fa==fc){
                f_alive[fid]=0;dead++;
            }else{
                V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};
                if(len2(cross(p1-p0,p2-p0))<1e-25f){
                    f_alive[fid]=0;dead++;
                }
            }
        }
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);

        vector<int> clean_vf;
        for(int fid:vf[keep])if(f_alive[fid]){
            V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},
               p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},
               p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};
            if(len2(cross(p1-p0,p2-p0))<1e-25f){
                f_alive[fid]=0;dead++;
            }else{
                clean_vf.push_back(fid);
            }
        }
        vf[keep].swap(clean_vf);

        uf_unite(keep,rem,nd2,new_pos);
        cur_nv--;
        stale=0;
    }

    // ---- Build output ----
    vector<int> remap(nv,-1);
    for(int i=0;i<nv;i++)if(v_alive[i]){remap[i]=(int)result.vx.size();result.vx.push_back(vx[i]);result.vy.push_back(vy[i]);result.vz.push_back(vz[i]);}

    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++)if(f_alive[i]){
        int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        V3 p0{result.vx[a],result.vy[a],result.vz[a]},p1{result.vx[b],result.vy[b],result.vz[b]},p2{result.vx[c],result.vy[c],result.vz[c]};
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

    vector<char> used(result.vx.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> remap2(result.vx.size(),-1);
    vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)result.vx.size();i++)if(used[i]){remap2[i]=(int)nvx.size();nvx.push_back(result.vx[i]);nvy.push_back(result.vy[i]);nvz.push_back(result.vz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap2[ofi[i]],b=remap2[ofj[i]],c=remap2[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
    }
    result.vx.swap(nvx);result.vy.swap(nvy);result.vz.swap(nvz);
    result.fi.swap(nfi);result.fj.swap(nfj);result.fk.swap(nfk);
    return result;
}

// ===== METHOD 2: Fixed FFT (v185 - NO double-counting bug) =====
Mesh fft_fixed(const vector<float>& vx,const vector<float>& vy,const vector<float>& vz,
                const vector<int>& fi,const vector<int>& fj,const vector<int>& fk,
                int nv,int nf,float haus_limit2){
    Mesh result;
    if(nv<=4){
        result.vx={0,1,0,0};result.vy={0,0,1,0};result.vz={0,0,0,1};
        result.fi={0,1,2};result.fj={0,3,1};result.fk={0,2,3};
        return result;
    }

    vector<float> min_d2(nv, 1e30f);
    vector<int> center_id(nv, -1);
    vector<float> cvx,cvy,cvz;

    cvx.push_back(vx[0]);cvy.push_back(vy[0]);cvz.push_back(vz[0]);
    int covered=0;
    for(int i=0;i<nv;i++){
        float d2=len2({vx[i]-cvx[0],vy[i]-cvy[0],vz[i]-cvz[0]});
        min_d2[i]=d2;center_id[i]=0;
        if(d2<=haus_limit2)covered++;
    }

    int maxc=min(nv,200000);
    while(covered<nv && (int)cvx.size()<maxc){
        int farthest=-1;float maxd=-1;
        for(int i=0;i<nv;i++){
            if(min_d2[i]>haus_limit2 && min_d2[i]>maxd){maxd=min_d2[i];farthest=i;}
        }
        if(farthest<0)break;
        int ci=(int)cvx.size();
        cvx.push_back(vx[farthest]);cvy.push_back(vy[farthest]);cvz.push_back(vz[farthest]);
        for(int i=0;i<nv;i++){
            float d2=len2({vx[i]-cvx[ci],vy[i]-cvy[ci],vz[i]-cvz[ci]});
            if(d2<min_d2[i]){
                if(min_d2[i]>haus_limit2 && d2<=haus_limit2)covered++;
                min_d2[i]=d2;center_id[i]=ci;
            }
        }
    }

    int C=(int)cvx.size();
    vector<int> cparent(C);
    for(int i=0;i<C;i++)cparent[i]=i;
    for(int i=0;i<C;i++){
        for(int j=i+1;j<C;j++){
            float d2=len2({cvx[i]-cvx[j],cvy[i]-cvy[j],cvz[i]-cvz[j]});
            if(d2<haus_limit2*0.09f){
                int ri=i,rj=j;
                while(cparent[ri]!=ri)ri=cparent[ri]=cparent[cparent[ri]];
                while(cparent[rj]!=rj)rj=cparent[rj]=cparent[cparent[rj]];
                if(ri!=rj)cparent[ri]=rj;
            }
        }
    }
    vector<int> merged_id(C,-1);
    vector<float> mx,my,mz;vector<int> mcnt;
    for(int i=0;i<C;i++){
        int ri=i;while(cparent[ri]!=ri)ri=cparent[ri]=cparent[cparent[ri]];
        if(merged_id[ri]<0){merged_id[ri]=(int)mx.size();mx.push_back(0);my.push_back(0);mz.push_back(0);mcnt.push_back(0);}
        int mi=merged_id[ri];
        mx[mi]+=cvx[i];my[mi]+=cvy[i];mz[mi]+=cvz[i];mcnt[mi]++;
    }
    for(int i=0;i<(int)mx.size();i++){float inv=1.0f/mcnt[i];mx[i]*=inv;my[i]*=inv;mz[i]*=inv;}

    vector<int> c2m(C);
    for(int i=0;i<C;i++){int ri=i;while(cparent[ri]!=ri)ri=cparent[ri]=cparent[cparent[ri]];c2m[i]=merged_id[ri];}

    vector<int> v2c(nv);
    for(int i=0;i<nv;i++)v2c[i]=c2m[center_id[i]];

    unordered_set<uint64_t,KH> fset;
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++){
        int a=v2c[fi[i]],b=v2c[fj[i]],c=v2c[fk[i]];
        if(a==b||b==c||a==c)continue;
        V3 p0{mx[a],my[a],mz[a]},p1{mx[b],my[b],mz[b]},p2{mx[c],my[c],mz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        int mn=min({a,b,c}),mxv=max({a,b,c}),md=a+b+c-mn-mxv;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mxv;
        if(fset.count(key))continue;
        fset.insert(key);
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }

    vector<char> used(mx.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> remap(mx.size(),-1);
    for(int i=0;i<(int)mx.size();i++)if(used[i]){remap[i]=(int)result.vx.size();result.vx.push_back(mx[i]);result.vy.push_back(my[i]);result.vz.push_back(mz[i]);}
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        result.fi.push_back(a);result.fj.push_back(b);result.fk.push_back(c);
    }
    return result;
}

void output_mesh(const Mesh& m){
    if(m.fi.size()<4||m.vx.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return;
    }
    string out;out.reserve(m.vx.size()*40+m.fi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)m.vx.size(),(int)m.fi.size());out.append(l,nn);
    for(int i=0;i<(int)m.vx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",m.vx[i],m.vy[i],m.vz[i]);out.append(l,nn);}
    for(int i=0;i<(int)m.fi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",m.fi[i]+1,m.fj[i]+1,m.fk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit2=(0.05f*diag)*(0.05f*diag);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    int target_nv=max(100,nv/20);
    Mesh m_ec=edge_collapse(vx,vy,vz,fi,fj,fk,nv,nf,haus_limit2,target_nv);
    Mesh m_fft=fft_fixed(vx,vy,vz,fi,fj,fk,nv,nf,haus_limit2);

    int v_ec=(int)m_ec.vx.size(), f_ec=(int)m_ec.fi.size();
    int v_fft=(int)m_fft.vx.size(), f_fft=(int)m_fft.fi.size();

    float s_ec=100.0f*(1.0f-(float)v_ec/(float)nv);
    float s_fft=100.0f*(1.0f-(float)v_fft/(float)nv);

    int min_faces = max(4, nf / 8);
    bool ec_ok = (f_ec >= min_faces);
    bool fft_ok = (f_fft >= min_faces);

    fprintf(stderr,"v191: ec(%dv,%df,s=%.2f,ok=%d) fft(%dv,%df,s=%.2f,ok=%d) orig=%dv,%df minf=%d\n",
        v_ec,f_ec,s_ec,ec_ok, v_fft,f_fft,s_fft,fft_ok, nv,nf,min_faces);

    if(fft_ok && (!ec_ok || v_fft < v_ec)){
        fprintf(stderr,"v191: using FFT\n");
        output_mesh(m_fft);
    } else if(ec_ok){
        fprintf(stderr,"v191: using EC\n");
        output_mesh(m_ec);
    } else {
        fprintf(stderr,"v191: both fail face check, using EC fallback\n");
        output_mesh(m_ec);
    }
    return 0;
}
