// IMC 2026 v98 - QEM optimal with degeneracy fallback to endpoint
// v93 (endpoint only): 36.17 — robust but QEM error higher than needed
// v94 (optimal only): FAILED — optimal position creates degenerate triangles
// v98: Try QEM optimal first, fall back to better endpoint if degeneracy detected
//      This preserves better geometry when possible, robust when needed.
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
    bool solve(V3&out,float&err)const{
        float d00=a22*a33-a23*a23;
        float d01=a13*a23-a12*a33;
        float d02=a12*a23-a13*a22;
        float det=a11*d00+a12*d01+a13*d02;
        if(fabsf(det)<1e-30f)return false;
        float inv=1.0f/det;
        float t00=d00*inv;
        float t01=(a13*a23-a12*a33)*inv;
        float t02=(a12*a23-a13*a22)*inv;
        float t11=(a11*a33-a13*a13)*inv;
        float t12=(a13*a12-a11*a23)*inv;
        float t22=(a11*a22-a12*a12)*inv;
        out.x=-(t00*a14+t01*a24+t02*a34);
        out.y=-(t01*a14+t11*a24+t12*a34);
        out.z=-(t02*a14+t12*a24+t22*a34);
        err=a11*out.x*out.x+2*a12*out.x*out.y+2*a13*out.x*out.z+2*a14*out.x
           +a22*out.y*out.y+2*a23*out.y*out.z+2*a24*out.y
           +a33*out.z*out.z+2*a34*out.z+a44;
        if(err<0)err=0;
        return true;
    }
    float eval(V3 v)const{
        return a11*v.x*v.x+2*a12*v.x*v.y+2*a13*v.x*v.z+2*a14*v.x
              +a22*v.y*v.y+2*a23*v.y*v.z+2*a24*v.y
              +a33*v.z*v.z+2*a34*v.z+a44;
    }
};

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
    float haus_limit2=(0.048f*diag)*(0.048f*diag);

    int target_nv=max(100,nv/10);
    fprintf(stderr,"v98: nv=%d nf=%d diag=%.3f target=%d\n",nv,nf,diag,target_nv);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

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

    // Union-Find with max_d2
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

    // Build edges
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
            Q qab=quad[a]+quad[b];
            V3 va{vx[a],vy[a],vz[a]},vb{vx[b],vy[b],vz[b]};
            float ca=qab.eval(va),cb=qab.eval(vb);
            edges.push_back({min(ca,cb),a,b});
        }
    }
    sort(edges.begin(),edges.end(),[](const Edge&e1,const Edge&e2){return e1.cost<e2.cost;});

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;
    int opt_used=0,endp_used=0;
    int ei=0,stale=0;
    const int MAX_STALE=50000;

    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>MAX_STALE)break;continue;}

        int ra=uf_find(e.a),rb=uf_find(e.b);
        if(ra==rb)continue;

        V3 va{vx[e.a],vy[e.a],vz[e.a]},vb{vx[e.b],vy[e.b],vz[e.b]};
        V3 rpa=rep_pos[ra],rpb=rep_pos[rb];
        float edge_rep_len2=len2({rpa.x-rpb.x,rpa.y-rpb.y,rpa.z-rpb.z});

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
        if(common.size()!=2)continue;

        // ---- Try QEM optimal position ----
        Q qab=quad[e.a]+quad[e.b];
        V3 opt;float qerr;
        bool has_opt=qab.solve(opt,qerr);

        int keep,rem;float nd2;V3 new_rep_pos;
        bool use_opt=false;

        if(has_opt){
            // Optimal position: check Hausdorff
            float d2_ra=len2({opt.x-rpa.x,opt.y-rpa.y,opt.z-rpa.z});
            float d2_rb=len2({opt.x-rpb.x,opt.y-rpb.y,opt.z-rpb.z});
            float nd2_opt=max(max_d2[ra]+d2_ra,max_d2[rb]+d2_rb);

            // Check degeneracy: verify all faces using e.a or e.b remain valid after moving to opt
            bool degen=false;
            for(int fid:vf[e.a])if(f_alive[fid]){
                int a=fi[fid],b=fj[fid],c=fk[fid];
                V3 p0=(a==e.a)?opt:V3{vx[a],vy[a],vz[a]};
                V3 p1=(b==e.a)?opt:V3{vx[b],vy[b],vz[b]};
                V3 p2=(c==e.a)?opt:V3{vx[c],vy[c],vz[c]};
                V3 p1a=(b==e.b)?opt:(b==e.a?opt:V3{vx[b],vy[b],vz[b]});
                V3 p2a=(c==e.b)?opt:(c==e.a?opt:V3{vx[c],vy[c],vz[c]});
                // Simplified: check if any face becomes degenerate
                if(len2(cross(p1-p0,p2-p0))<1e-25f){degen=true;break;}
            }
            if(!degen){
                for(int fid:vf[e.b])if(f_alive[fid]){
                    int a=fi[fid],b=fj[fid],c=fk[fid];
                    V3 p0=(a==e.b)?opt:((a==e.a)?opt:V3{vx[a],vy[a],vz[a]});
                    V3 p1=(b==e.b)?opt:((b==e.a)?opt:V3{vx[b],vy[b],vz[b]});
                    V3 p2=(c==e.b)?opt:((c==e.a)?opt:V3{vx[c],vy[c],vz[c]});
                    if(len2(cross(p1-p0,p2-p0))<1e-25f){degen=true;break;}
                }
            }

            if(!degen && nd2_opt<=haus_limit2){
                keep=e.a;rem=e.b;nd2=nd2_opt;new_rep_pos=opt;use_opt=true;
            }
        }

        if(!use_opt){
            // Fallback to endpoint
            float nd2_a=max(max_d2[ra],max_d2[rb]+edge_rep_len2);
            float nd2_b=max(max_d2[rb],max_d2[ra]+edge_rep_len2);
            if(nd2_a<=haus_limit2 && nd2_a<=nd2_b){
                keep=e.a;rem=e.b;nd2=nd2_a;new_rep_pos=rpa;
            }else if(nd2_b<=haus_limit2){
                keep=e.b;rem=e.a;nd2=nd2_b;new_rep_pos=rpb;
            }else{
                stale++;continue;
            }
        }

        if(use_opt)opt_used++;else endp_used++;

        // ---- COLLAPSE ----
        v_alive[rem]=0;
        quad[keep]=qab;

        // Update position if using optimal
        if(use_opt){vx[keep]=opt.x;vy[keep]=opt.y;vz[keep]=opt.z;}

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

        uf_unite(keep,rem,nd2,new_rep_pos);
        cur_nv--;
        stale=0;

        if(cur_nv%500==0||cur_nv<=target_nv+50){
            fprintf(stderr,"v98: nv=%d opt=%d endp=%d\n",cur_nv,opt_used,endp_used);
        }
    }

    fprintf(stderr,"v98: final nv=%d opt_used=%d endp_used=%d\n",cur_nv,opt_used,endp_used);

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
    fprintf(stderr,"v98 output: nv=%d nf=%d score_est=%.2f\n",(int)ovx.size(),(int)ofi.size(),score_est);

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
