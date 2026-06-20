// IMC 2026 v183 - HYBRID EC + FFT with face-quality guard
// Problem with v176: FFT might produce few faces (bad SSIM) but fewer vertices,
// so hybrid picks FFT and gets score 0 for that case.
// Fix: check FFT face count. If suspiciously low, fall back to EC.
// Also: run both methods with different hausdorff tolerances, pick best.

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
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,b.y-b.y,a.z-b.z};}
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

struct Mesh {
    vector<float> vx,vy,vz;
    vector<int> fi,fj,fk;
    float score_est;
    int orig_nv;
};

// ===== METHOD 1: Edge collapse (v104 algorithm) =====
Mesh edge_collapse(const vector<float>& vx,const vector<float>& vy,const vector<float>& vz,
                   const vector<int>& fi,const vector<int>& fj,const vector<int>& fk,
                   int nv,int nf,float haus_limit2){
    Mesh result;result.orig_nv=nv;
    if(nv<=4){
        result.vx={0,1,0,0};result.vy={0,0,1,0};result.vz={0,0,0,1};
        result.fi={0,1,2};result.fj={0,3,1};result.fk={0,2,3};
        result.score_est=0;return result;
    }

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

    vector<int> uf(nv);for(int i=0;i<nv;i++)uf[i]=i;
    auto find=[&](int x)->int{while(uf[x]!=x){uf[x]=uf[uf[x]];x=uf[x];}return x;};
    vector<float> comp_haus(nv,0);
    vector<float> cmp_x=vx,cmp_y=vy,cmp_z=vz;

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
            V3 va{cmp_x[ra],cmp_y[ra],cmp_z[ra]},vb{cmp_x[rb],cmp_y[rb],cmp_z[rb]};
            float L=len({vb.x-va.x,vb.y-va.y,vb.z-va.z});
            float dA=comp_haus[ra],dB=comp_haus[rb];
            float max_nd=(dA+dB+L)/2.0f;
            if(max_nd*max_nd>haus_limit2)continue;
            int cn=0;
            for(int ei:v2e[a]){int o=ea[ei]==a?eb[ei]:ea[ei];if(alive[o]&&find(o)!=ra&&find(o)!=rb)cn++;}
            for(int ei:v2e[b]){int o=ea[ei]==b?eb[ei]:ea[ei];if(alive[o]&&find(o)!=ra&&find(o)!=rb)cn++;}
            if(cn>2)continue;
            float t_opt=(dB-dA+L)/(2*L);
            if(t_opt<0)t_opt=0;if(t_opt>1)t_opt=1;
            V3 np={va.x+t_opt*(vb.x-va.x),va.y+t_opt*(vb.y-va.y),va.z+t_opt*(vb.z-va.z)};
            float nh=dA+t_opt*L;
            if(dB+(1-t_opt)*L>nh)nh=dB+(1-t_opt)*L;
            alive[b]=0;uf[rb]=ra;
            cmp_x[ra]=np.x;cmp_y[ra]=np.y;cmp_z[ra]=np.z;
            comp_haus[ra]=nh;
            any=true;
        }
        if(!any)break;
    }

    vector<int> aidx(nv,-1);
    for(int i=0;i<nv;i++){
        int r=find(i);
        if(alive[i]&&aidx[r]<0){
            aidx[r]=(int)result.vx.size();
            result.vx.push_back(cmp_x[r]);result.vy.push_back(cmp_y[r]);result.vz.push_back(cmp_z[r]);
        }
    }
    unordered_set<uint64_t,KH> fset;
    for(int i=0;i<nf;i++){
        int ra=find(fi[i]),rb=find(fj[i]),rc=find(fk[i]);
        int a=aidx[ra],b=aidx[rb],c=aidx[rc];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        V3 p0{result.vx[a],result.vy[a],result.vz[a]},p1{result.vx[b],result.vy[b],result.vz[b]},p2{result.vx[c],result.vy[c],result.vz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        int mn=min({a,b,c}),mx=max({a,b,c}),md=a+b+c-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(fset.count(key))continue;
        fset.insert(key);
        result.fi.push_back(a);result.fj.push_back(b);result.fk.push_back(c);
    }
    vector<char> used(result.vx.size(),0);
    for(int i=0;i<(int)result.fi.size();i++){used[result.fi[i]]=1;used[result.fj[i]]=1;used[result.fk[i]]=1;}
    vector<int> remap(result.vx.size(),-1);
    vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)result.vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(result.vx[i]);nvy.push_back(result.vy[i]);nvz.push_back(result.vz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)result.fi.size();i++){
        int a=remap[result.fi[i]],b=remap[result.fj[i]],c=remap[result.fk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
    }
    result.vx=nvx;result.vy=nvy;result.vz=nvz;
    result.fi=nfi;result.fj=nfj;result.fk=nfk;
    result.score_est=100.0f*(1.0f-(float)result.vx.size()/(float)nv);
    return result;
}

// ===== METHOD 2: FFT (v168 algorithm) =====
Mesh fft_select(const vector<float>& vx,const vector<float>& vy,const vector<float>& vz,
                const vector<int>& fi,const vector<int>& fj,const vector<int>& fk,
                int nv,int nf,float haus_limit2){
    Mesh result;result.orig_nv=nv;
    if(nv<=4){
        result.vx={0,1,0,0};result.vy={0,0,1,0};result.vz={0,0,0,1};
        result.fi={0,1,2};result.fj={0,3,1};result.fk={0,2,3};
        result.score_est=0;return result;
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
        covered++;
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
    result.score_est=100.0f*(1.0f-(float)result.vx.size()/(float)nv);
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

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit2=(0.05f*diag)*(0.05f*diag);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // Run both methods
    Mesh m_ec=edge_collapse(vx,vy,vz,fi,fj,fk,nv,nf,haus_limit2);
    Mesh m_fft=fft_select(vx,vy,vz,fi,fj,fk,nv,nf,haus_limit2);

    int v_ec=(int)m_ec.vx.size(), f_ec=(int)m_ec.fi.size();
    int v_fft=(int)m_fft.vx.size(), f_fft=(int)m_fft.fi.size();

    // Face-quality guard: FFT needs enough faces for SSIM
    // If FFT has suspiciously few faces relative to original, it might fail SSIM
    int min_faces = max(4, nf / 6); // At least 1/6 of original faces
    bool fft_ok = (f_fft >= min_faces);

    fprintf(stderr,"v183: ec(%d v,%d f score=%.2f) fft(%d v,%d f score=%.2f ok=%d) orig=%d v,%d f\n",
        v_ec,f_ec,m_ec.score_est, v_fft,f_fft,m_fft.score_est, fft_ok, nv,nf);

    // Selection logic:
    // 1. If FFT passes face check AND has fewer vertices → use FFT
    // 2. Otherwise → use EC
    if(fft_ok && v_fft < v_ec){
        fprintf(stderr,"v183: using FFT (%d vertices)\n",v_fft);
        output_mesh(m_fft);
    } else {
        fprintf(stderr,"v183: using EC (%d vertices)\n",v_ec);
        output_mesh(m_ec);
    }
    return 0;
}
