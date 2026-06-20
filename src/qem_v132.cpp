// IMC 2026 v132 - Pure QEM edge collapse with heap, NO Hausdorff check
// Diagnostic: see if pure QEM simplification can naturally satisfy Hausdorff/SSIM.
// Standard Garland-Heckbert 1997 with heap (priority queue).
// Target: nv/5 (80% reduction, score ~80).

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <set>
#include <cstdint>
#include <algorithm>
using namespace std;

struct V3{float x,y,z;};
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V3 operator+(V3 a,V3 b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
inline V3 operator*(V3 a,float f){return {a.x*f,a.y*f,a.z*f};}
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

struct KH{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};

// Symmetric 4x4 matrix for quadric error
struct Quadric{
    float a11,a12,a13,a14,a22,a23,a24,a33,a34,a44;
    Quadric(){a11=a12=a13=a14=a22=a23=a24=a33=a34=a44=0;}
    Quadric(float a,float b,float c,float d){
        a11=a*a;a12=a*b;a13=a*c;a14=a*d;
        a22=b*b;a23=b*c;a24=b*d;
        a33=c*c;a34=c*d;
        a44=d*d;
    }
    Quadric& operator+=(const Quadric&o){
        a11+=o.a11;a12+=o.a12;a13+=o.a13;a14+=o.a14;
        a22+=o.a22;a23+=o.a23;a24+=o.a24;
        a33+=o.a33;a34+=o.a34;a44+=o.a44;
        return*this;
    }
    float eval(V3 v)const{
        return a11*v.x*v.x+2*a12*v.x*v.y+2*a13*v.x*v.z+2*a14*v.x
              +a22*v.y*v.y+2*a23*v.y*v.z+2*a24*v.y
              +a33*v.z*v.z+2*a34*v.z+a44;
    }
    // Minimize quadric → solve 3x3 linear system
    V3 opt_pos()const{
        float det=a11*(a22*a33-a23*a23)-a12*(a12*a33-a23*a13)+a13*(a12*a23-a22*a13);
        if(fabsf(det)<1e-30f)return{0,0,0};
        float id=1.0f/det;
        float x=-(a14*(a22*a33-a23*a23)-a12*(a24*a33-a23*a34)+a13*(a24*a23-a22*a34))*id;
        float y=-(a11*(a24*a33-a23*a34)-a14*(a12*a33-a13*a23)+a13*(a12*a34-a24*a13))*id;
        float z=-(a11*(a22*a34-a23*a24)-a12*(a12*a34-a24*a13)+a14*(a12*a23-a22*a13))*id;
        return{x,y,z};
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
    for(int i=0;i<nv;++i){while(*p&&*p<=' ')++p;++p;vx[i]=strtof(p,&p);vy[i]=strtof(p,&p);vz[i]=strtof(p,&p);}
    for(int i=0;i<nf;++i){while(*p&&*p<=' ')++p;++p;fi[i]=(int)strtol(p,&p,10)-1;fj[i]=(int)strtol(p,&p,10)-1;fk[i]=(int)strtol(p,&p,10)-1;}
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv0,nf0;
    load(sx,sy,sz,ifi,ifj,ifk,nv0,nf0);
    if(nv0<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float diag=sqrtf((*max_element(sx,sx+nv0)-*min_element(sx,sx+nv0))*(*max_element(sx,sx+nv0)-*min_element(sx,sx+nv0))+
                    (*max_element(sy,sy+nv0)-*min_element(sy,sy+nv0))*(*max_element(sy,sy+nv0)-*min_element(sy,sy+nv0))+
                    (*max_element(sz,sz+nv0)-*min_element(sz,sz+nv0))*(*max_element(sz,sz+nv0)-*min_element(sz,sz+nv0)));
    float haus_limit2=(0.049f*diag)*(0.049f*diag);
    int target_nv=max(10,(int)(nv0*0.20f)); // aim for 80% reduction, score ~80
    fprintf(stderr,"v132: nv=%d nf=%d diag=%.3f target_nv=%d\n",nv0,nf0,diag,target_nv);

    vector<float> vx(sx,sx+nv0),vy(sy,sy+nv0),vz(sz,sz+nv0);
    vector<int> fi(ifi,ifi+nf0),fj(ifj,ifj+nf0),fk(ifk,ifk+nf0);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    int nv=nv0,nf=nf0;

    // Build static face quadrics from ORIGINAL mesh
    vector<Quadric> quad(nv);
    for(int i=0;i<nf;i++){
        V3 p0{vx[fi[i]],vy[fi[i]],vz[fi[i]]};
        V3 p1{vx[fj[i]],vy[fj[i]],vz[fj[i]]};
        V3 p2{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(p1-p0,p2-p0);
        float area2=len2(n);
        if(area2<1e-30f)continue;
        float il=1.0f/sqrtf(area2);n=n*il;
        float d=-dot(n,p0);
        Quadric q(n.x,n.y,n.z,d);
        quad[fi[i]]+=q;quad[fj[i]]+=q;quad[fk[i]]+=q;
    }

    // Vertex → face adjacency
    vector<vector<int>> vf(nv);
    for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    vector<char> v_alive(nv,1),f_alive(nf,1);
    int cur_nv=nv;

    // Priority queue for edges (min-heap by QEM cost)
    // Use set for updatable priority queue
    struct HeapEntry{float cost;int a;int b;int64_t stamp;};
    struct Cmp{bool operator()(const HeapEntry&x,const HeapEntry&y)const{
        if(fabsf(x.cost-y.cost)>1e-12f)return x.cost<y.cost;
        if(x.a!=y.a)return x.a<y.a;
        if(x.b!=y.b)return x.b<y.b;
        return x.stamp<y.stamp;
    }};
    set<HeapEntry,Cmp> heap;
    int64_t stamp_counter=0;

    // Map edge → current heap entry (for deletion on update)
    unordered_map<uint64_t,HeapEntry,KH> edge_entry;

    auto add_edge=[&](int a,int b){
        if(a==b||!v_alive[a]||!v_alive[b])return;
        if(a>b)swap(a,b);
        uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
        // Compute QEM cost: minimize (quad[a]+quad[b]) along edge
        Quadric Q=quad[a];Q+=quad[b];
        V3 opt=Q.opt_pos();
        // Clamp optimal position to edge segment
        V3 va{vx[a],vy[a],vz[a]},vb{vx[b],vy[b],vz[b]};
        V3 dir=vb-va;float L2=len2(dir);
        float t=0.5f;
        if(L2>1e-20f){
            t=dot(opt-va,dir)/L2;
            if(t<0)t=0;if(t>1)t=1;
        }
        V3 pos=va+dir*t;
        float cost=Q.eval(pos);
        HeapEntry e{cost,a,b,stamp_counter++};
        edge_entry[key]=e;
        heap.insert(e);
    };

    // Initialize: add all edges
    unordered_set<uint64_t,KH> eSet;
    for(int i=0;i<nf;i++){
        for(int k=0;k<3;k++){
            int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}
            if(a>b)swap(a,b);
            uint64_t key=((uint64_t)(uint32_t)a<<32)|(uint32_t)b;
            if(eSet.count(key))continue;eSet.insert(key);
            add_edge(a,b);
        }
    }

    int success=0,reject_link=0;
    while(cur_nv>target_nv&&!heap.empty()){
        // Pop min-cost edge
        HeapEntry e=*heap.begin();heap.erase(heap.begin());
        if(!v_alive[e.a]||!v_alive[e.b])continue;

        // Check if this entry is stale
        uint64_t key=e.a<e.b?((uint64_t)(uint32_t)e.a<<32)|(uint32_t)e.b:((uint64_t)(uint32_t)e.b<<32)|(uint32_t)e.a;
        auto it=edge_entry.find(key);
        if(it==edge_entry.end()||it->second.stamp!=e.stamp)continue;
        edge_entry.erase(it);

        // Link condition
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
        n_a.erase(e.a);n_a.erase(e.b);n_b.erase(e.a);n_b.erase(e.b);
        int cn=0;
        for(int v:n_a)if(n_b.count(v))cn++;
        if(cn!=2){reject_link++;continue;}

        // Compute optimal collapse position
        Quadric Q=quad[e.a];Q+=quad[e.b];
        V3 opt=Q.opt_pos();
        V3 va{vx[e.a],vy[e.a],vz[e.a]},vb{vx[e.b],vy[e.b],vz[e.b]};
        V3 dir=vb-va;float L2=len2(dir);
        float t=0.5f;
        if(L2>1e-20f){
            t=dot(opt-va,dir)/L2;
            if(t<0)t=0;if(t>1)t=1;
        }
        V3 new_pos=va+dir*t;

        // NO Hausdorff check! Pure QEM.

        // Collapse
        int keep=e.a,rem=e.b;
        v_alive[rem]=0;
        vx[keep]=new_pos.x;vy[keep]=new_pos.y;vz[keep]=new_pos.z;
        quad[keep]+=quad[rem];

        // Update faces
        for(int fid:vf[rem]){
            if(!f_alive[fid])continue;
            int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];
            if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;
            if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;}
            else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;}
        }
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);

        // Clean vf[keep]
        vector<int> clean;
        for(int fid:vf[keep])if(f_alive[fid]){
            int a=fi[fid],b=fj[fid],c=fk[fid];
            V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
            if(len2(cross(p1-p0,p2-p0))<1e-25f)f_alive[fid]=0;else clean.push_back(fid);
        }
        vf[keep].swap(clean);

        // Remove stale heap entries for old edges, add new edges
        // Delete all entries involving rem or keep from edge_entry
        // (Simplified: just don't update, handle stale on pop)
        // Add new edges incident to keep
        for(int fid:vf[keep])if(f_alive[fid]){
            int a=fi[fid],b=fj[fid],c=fk[fid];
            if(a==keep){add_edge(a,b);add_edge(a,c);}
            if(b==keep){add_edge(b,a);add_edge(b,c);}
            if(c==keep){add_edge(c,a);add_edge(c,b);}
        }

        cur_nv--;success++;
        if(success%500==0)fprintf(stderr,"v132: nv=%d ok=%d l_rej=%d heap=%d\n",cur_nv,success,reject_link,(int)heap.size());
    }
    fprintf(stderr,"v132: final nv=%d ok=%d l_rej=%d\n",cur_nv,success,reject_link);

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
    // Dedup faces
    unordered_set<uint64_t,KH> seen;
    vector<int> dfi,dfj,dfk;
    for(int i=0;i<(int)ofi.size();i++){
        int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]});
        int md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
        uint64_t h=((uint64_t)(uint32_t)mn<<40)|((uint64_t)(uint32_t)md<<20)|(uint64_t)(uint32_t)mx;
        if(!seen.count(h)){seen.insert(h);dfi.push_back(ofi[i]);dfj.push_back(ofj[i]);dfk.push_back(ofk[i]);}
    }
    ofi.swap(dfi);ofj.swap(dfj);ofk.swap(dfk);
    // Remove unreferenced vertices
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
    fprintf(stderr,"v132 output: nv=%d nf=%d score≈%.2f\n",(int)fvx.size(),(int)ffi.size(),100.0f*(1.0f-(float)fvx.size()/(float)nv0));
    if(ffi.size()<4||fvx.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(fvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)fvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)fvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",fvx[i],fvy[i],fvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
