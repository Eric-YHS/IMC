// IMC 2026 v185 - FFT with FIXED double-counting bug
// Bug: covered++ for new center vertex, then update loop also counts it → double count
// Fix: don't do covered++ before the update loop; let the loop handle it
// This ensures FFT correctly covers ALL vertices within haus_limit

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
    float haus_limit2=(0.05f*diag)*(0.05f*diag);

    fprintf(stderr,"v185: nv=%d nf=%d diag=%.3f (FIXED FFT)\n",nv,nf,diag);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // ===== FFT with FIXED coverage counting =====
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
        // FIX: Don't do covered++ here! The update loop below handles it.
        // The old code had covered++ which double-counts when the loop also counts it.
        for(int i=0;i<nv;i++){
            float d2=len2({vx[i]-cvx[ci],vy[i]-cvy[ci],vz[i]-cvz[ci]});
            if(d2<min_d2[i]){
                if(min_d2[i]>haus_limit2 && d2<=haus_limit2)covered++;
                min_d2[i]=d2;center_id[i]=ci;
            }
        }
    }

    fprintf(stderr,"v185 FFT: %d centers covering %d/%d vertices\n",(int)cvx.size(),covered,nv);

    // Verify all vertices are covered
    int not_covered=0;
    for(int i=0;i<nv;i++)if(min_d2[i]>haus_limit2)not_covered++;
    fprintf(stderr,"v185 FFT: %d vertices NOT covered within limit\n",not_covered);

    // Merge close centers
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

    // Build faces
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
    vector<float> ovx,ovy,ovz;
    for(int i=0;i<(int)mx.size();i++)if(used[i]){remap[i]=(int)ovx.size();ovx.push_back(mx[i]);ovy.push_back(my[i]);ovz.push_back(mz[i]);}
    vector<int> ffi,ffj,ffk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        ffi.push_back(a);ffj.push_back(b);ffk.push_back(c);
    }

    float score_est=100.0f*(1.0f-(float)ovx.size()/(float)nv);
    fprintf(stderr,"v185 output: nv=%d nf=%d score=%.2f\n",(int)ovx.size(),(int)ffi.size(),score_est);

    if(ffi.size()<4||ovx.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

    string out;out.reserve(ovx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
