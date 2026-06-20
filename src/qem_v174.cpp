// IMC 2026 v174 - FFT + Lloyd relaxation + greedy center removal
// Improves v168 by optimizing center positions then removing redundant ones
// Key insight: FFT centers at original vertex positions are suboptimal;
// moving to centroids reduces max distance, potentially allowing fewer centers

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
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

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit2=(0.05f*diag)*(0.05f*diag);
    float haus_limit=sqrtf(haus_limit2);

    fprintf(stderr,"v174: nv=%d nf=%d diag=%.3f haus=%.4f (FFT+Lloyd+greedy removal)\n",nv,nf,diag,haus_limit);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // --- Farthest-First Traversal ---
    vector<float> min_d2(nv, 1e30f);
    vector<int> center_id(nv, -1);
    vector<float> cvx,cvy,cvz;

    // First center: pick vertex 0
    cvx.push_back(vx[0]);cvy.push_back(vy[0]);cvz.push_back(vz[0]);
    int covered=0;
    for(int i=0;i<nv;i++){
        float d2=len2({vx[i]-cvx[0],vy[i]-cvy[0],vz[i]-cvz[0]});
        min_d2[i]=d2;
        center_id[i]=0;
        if(d2<=haus_limit2)covered++;
    }

    int max_centers=min(nv, 200000);
    while(covered<nv && (int)cvx.size()<max_centers){
        int farthest=-1;float max_d2=-1;
        for(int i=0;i<nv;i++){
            if(min_d2[i]>haus_limit2 && min_d2[i]>max_d2){
                max_d2=min_d2[i];farthest=i;
            }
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
    fprintf(stderr,"v174: FFT selected %d centers, covered=%d/%d\n",C,covered,nv);

    // --- Lloyd relaxation (move centers to centroids) ---
    for(int iter=0;iter<5;iter++){
        // Re-assign vertices to nearest center
        vector<int> assign(nv), cnt(C,0);
        vector<float> sx_c(C,0),sy_c(C,0),sz_c(C,0);
        float max_d2_after=0;
        for(int i=0;i<nv;i++){
            float best_d2=1e30f;int best_c=-1;
            for(int j=0;j<C;j++){
                float d2=len2({vx[i]-cvx[j],vy[i]-cvy[j],vz[i]-cvz[j]});
                if(d2<best_d2){best_d2=d2;best_c=j;}
            }
            assign[i]=best_c;
            cnt[best_c]++;
            sx_c[best_c]+=vx[i];sy_c[best_c]+=vy[i];sz_c[best_c]+=vz[i];
            if(best_d2>max_d2_after)max_d2_after=best_d2;
        }
        fprintf(stderr,"v174: Lloyd iter %d: max_d2=%.6f haus_limit2=%.6f\n",iter,sqrtf(max_d2_after),sqrtf(haus_limit2));

        // Move centers to centroids
        for(int j=0;j<C;j++){
            if(cnt[j]>0){
                float inv=1.0f/cnt[j];
                cvx[j]=sx_c[j]*inv;cvy[j]=sy_c[j]*inv;cvz[j]=sz_c[j]*inv;
            }
        }
    }

    // --- Greedy removal of redundant centers ---
    // For each center, check if all its assigned vertices are covered by other centers
    vector<char> removed(C,0);
    for(int j=0;j<C;j++){
        if(removed[j])continue;
        // Check if all vertices assigned to center j can be covered by others
        bool can_remove=true;
        for(int i=0;i<nv;i++){
            if(center_id[i]!=j)continue;
            // Check if any other non-removed center covers this vertex
            bool covered_by_other=false;
            float best_other_d2=1e30f;
            for(int k=0;k<C;k++){
                if(k==j||removed[k])continue;
                float d2=len2({vx[i]-cvx[k],vy[i]-cvy[k],vz[i]-cvz[k]});
                if(d2<=haus_limit2){covered_by_other=true;break;}
                if(d2<best_other_d2)best_other_d2=d2;
            }
            if(!covered_by_other){can_remove=false;break;}
        }
        if(can_remove){
            removed[j]=1;
            // Re-assign vertices to nearest remaining center
            for(int i=0;i<nv;i++){
                if(center_id[i]!=j)continue;
                float best_d2=1e30f;int best_c=-1;
                for(int k=0;k<C;k++){
                    if(removed[k])continue;
                    float d2=len2({vx[i]-cvx[k],vy[i]-cvy[k],vz[i]-cvz[k]});
                    if(d2<best_d2){best_d2=d2;best_c=k;}
                }
                center_id[i]=best_c;
            }
        }
    }
    int kept=0;
    for(int j=0;j<C;j++)if(!removed[j])kept++;
    fprintf(stderr,"v174: greedy removal: %d/%d centers removed, %d kept\n",C-kept,C,kept);

    // Build remap: old center index → new output vertex index
    vector<int> cremap(C,-1);
    vector<float> out_x,out_y,out_z;
    for(int j=0;j<C;j++){
        if(!removed[j]){
            cremap[j]=(int)out_x.size();
            out_x.push_back(cvx[j]);out_y.push_back(cvy[j]);out_z.push_back(cvz[j]);
        }
    }

    // Map vertices to output centers
    vector<int> v_to_out(nv);
    for(int i=0;i<nv;i++){
        int cid=center_id[i];
        // Find nearest non-removed center
        if(removed[cid]){
            float best_d2=1e30f;int best_c=-1;
            for(int k=0;k<C;k++){
                if(removed[k])continue;
                float d2=len2({vx[i]-cvx[k],vy[i]-cvy[k],vz[i]-cvz[k]});
                if(d2<best_d2){best_d2=d2;best_c=k;}
            }
            cid=best_c;
        }
        v_to_out[i]=cremap[cid];
    }

    // Build output faces
    unordered_set<uint64_t,KH> face_set;
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++){
        int a=v_to_out[fi[i]],b=v_to_out[fj[i]],c=v_to_out[fk[i]];
        if(a==b||b==c||a==c)continue;
        V3 p0{out_x[a],out_y[a],out_z[a]},p1{out_x[b],out_y[b],out_z[b]},p2{out_x[c],out_y[c],out_z[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        int mn=min({a,b,c}),mx=max({a,b,c});
        int md=a+b+c-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(face_set.count(key))continue;
        face_set.insert(key);
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }

    // Remove unreferenced vertices
    vector<char> used(out_x.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> remap(out_x.size(),-1);
    vector<float> fvx,fvy,fvz;
    for(int i=0;i<(int)out_x.size();i++)if(used[i]){remap[i]=(int)fvx.size();fvx.push_back(out_x[i]);fvy.push_back(out_y[i]);fvz.push_back(out_z[i]);}
    vector<int> ffi,ffj,ffk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        ffi.push_back(a);ffj.push_back(b);ffk.push_back(c);
    }

    float score_est=100.0f*(1.0f-(float)fvx.size()/(float)nv);
    fprintf(stderr,"v174 output: nv=%d nf=%d centers_kept=%d score=%.2f\n",
        (int)fvx.size(),(int)ffi.size(),kept,score_est);

    if(ffi.size()<4||fvx.size()<4){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

    string out;out.reserve(fvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)fvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)fvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",fvx[i],fvy[i],fvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
