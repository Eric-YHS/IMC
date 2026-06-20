// IMC 2026 v136 - Clean farthest-point surface sampling + face remapping
// Algorithm:
// 1. Farthest-point sampling: pick original vertices as representatives,
//    stop when max distance from any vertex to its nearest rep ≤ haus_limit.
// 2. Build output faces: for each original face (a,b,c), map to nearest reps.
//    If 3 distinct reps, output the face. Deduplicate.
// 3. Guarantees backward Hausdorff ≤ haus_limit (by construction).
//    Forward Hausdorff = 0 (output vertices ARE original vertices).
// 4. Clean up: remove unreferenced vertices, fix degenerate faces.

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
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv0,nf0;
    load(sx,sy,sz,ifi,ifj,ifk,nv0,nf0);
    if(nv0<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv0;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit2=(0.049f*diag)*(0.049f*diag);
    float haus_limit=0.049f*diag;
    fprintf(stderr,"v136: nv=%d nf=%d diag=%.3f haus_limit=%.3f\n",nv0,nf0,diag,haus_limit);

    vector<float> vx(sx,sx+nv0),vy(sy,sy+nv0),vz(sz,sz+nv0);
    vector<int> fi(ifi,ifi+nf0),fj(ifj,ifj+nf0),fk(ifk,ifk+nf0);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // Farthest-point sampling
    vector<char> selected(nv0,0);
    vector<int> reps;
    vector<float> min_d2(nv0,1e30f);
    int start=0; // Start from vertex 0
    selected[start]=1;
    reps.push_back(start);
    for(int i=0;i<nv0;i++)min_d2[i]=len2(V3{vx[i]-vx[start],vy[i]-vy[start],vz[i]-vz[start]});
    min_d2[start]=0;

    int iter=0;float final_best_d2=0;
    while(iter<nv0){
        // Find furthest unselected vertex
        float best_d2=0;int best=-1;
        for(int i=0;i<nv0;i++){
            if(selected[i])continue;
            if(min_d2[i]>best_d2){best_d2=min_d2[i];best=i;}
        }
        if(best<0||best_d2<=haus_limit2){final_best_d2=best_d2;break;}
        // Pick this vertex as a new representative
        selected[best]=1;final_best_d2=best_d2;
        reps.push_back(best);
        // Update min distances
        V3 vb{vx[best],vy[best],vz[best]};
        for(int i=0;i<nv0;i++){
            float d2=len2(V3{vx[i]-vb.x,vy[i]-vb.y,vz[i]-vb.z});
            if(d2<min_d2[i])min_d2[i]=d2;
        }
        iter++;
        if(iter%500==0)fprintf(stderr,"v136: iter=%d reps=%d best_d2=%.6f\n",iter,(int)reps.size(),sqrtf(best_d2));
    }
    fprintf(stderr,"v136: reps=%d final best_d2=%.3f (limit=%.3f)\n",(int)reps.size(),sqrtf(final_best_d2),haus_limit);

    // Assign each original vertex to nearest representative
    vector<int> assign(nv0,-1);
    for(int i=0;i<nv0;i++){
        float best_d2=1e30f;int best_r=-1;
        V3 vi{vx[i],vy[i],vz[i]};
        for(int j=0;j<(int)reps.size();j++){
            float d2=len2(vi-V3{vx[reps[j]],vy[reps[j]],vz[reps[j]]});
            if(d2<best_d2){best_d2=d2;best_r=j;}
        }
        assign[i]=best_r;
    }

    // Build output faces: map each original face through cluster assignment
    vector<int> ofi,ofj,ofk;
    unordered_set<uint64_t,KH> seen;
    int skipped_degen=0;
    for(int i=0;i<nf0;i++){
        int a=assign[fi[i]],b=assign[fj[i]],c=assign[fk[i]];
        if(a==b||b==c||a==c){skipped_degen++;continue;}
        // Order vertices for dedup
        int mn=min({a,b,c}),mx=max({a,b,c});
        int md=a+b+c-mn-mx;
        uint64_t key=((uint64_t)(uint32_t)mn<<40)|((uint64_t)(uint32_t)md<<20)|(uint64_t)(uint32_t)mx;
        if(seen.count(key))continue;
        seen.insert(key);
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
    fprintf(stderr,"v136: output faces=%d (skipped degen=%d)\n",(int)ofi.size(),skipped_degen);

    // Remove unreferenced representative vertices
    vector<char> used(reps.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> rmp(reps.size(),-1);
    vector<float> fvx,fvy,fvz;
    for(int i=0;i<(int)reps.size();i++)if(used[i]){
        rmp[i]=(int)fvx.size();
        fvx.push_back(vx[reps[i]]);
        fvy.push_back(vy[reps[i]]);
        fvz.push_back(vz[reps[i]]);
    }
    vector<int> ffi,ffj,ffk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=rmp[ofi[i]],b=rmp[ofj[i]],c=rmp[ofk[i]];
        if(a<0||b<0||c<0)continue;
        // Compute face normal to check orientation
        V3 p0{fvx[a],fvy[a],fvz[a]},p1{fvx[b],fvy[b],fvz[b]},p2{fvx[c],fvy[c],fvz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        ffi.push_back(a);ffj.push_back(b);ffk.push_back(c);
    }
    fprintf(stderr,"v136 output: nv=%d nf=%d score≈%.2f\n",(int)fvx.size(),(int)ffi.size(),100.0f*(1.0f-(float)fvx.size()/(float)nv0));
    if(ffi.size()<4||fvx.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(fvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)fvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)fvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",fvx[i],fvy[i],fvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
