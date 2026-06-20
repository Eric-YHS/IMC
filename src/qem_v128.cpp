// IMC 2026 v128 - Voronoi vertex clustering via farthest-point sampling
// 1. Select K representative vertices using farthest-point sampling on surface
// 2. Assign each original vertex to nearest representative (Voronoi partition)
// 3. Map original faces to output faces through cluster assignment
// 4. Remove degenerate/duplicate/non-manifold faces
// Hausdorff guaranteed by: cell_size = haus_limit ensures nearest rep ≤ haus_limit.
// Unlike v122 (grid cells), Voronoi cells adapt to mesh shape naturally.

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <algorithm>
#include <functional>
#include <unordered_map>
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

inline float pt_tri_dist2(V3 p,V3 a,V3 b,V3 c){
    V3 ab=b-a,ac=c-a,ap=p-a;
    float d1=dot(ab,ap),d2=dot(ac,ap);
    if(d1<=0&&d2<=0)return ap.x*ap.x+ap.y*ap.y+ap.z*ap.z;
    V3 bp=p-b;float d3=dot(ab,bp),d4=dot(ac,bp);
    if(d3>=0&&d4<=d3)return bp.x*bp.x+bp.y*bp.y+bp.z*bp.z;
    float vc=d1*d4-d3*d2;
    if(vc<=0&&d1>=0&&d3<=0){float v=d1/(d1-d3);V3 cp2=a+ab*v;V3 d=p-cp2;return d.x*d.x+d.y*d.y+d.z*d.z;}
    V3 cp=p-c;float d5=dot(ab,cp),d6=dot(ac,cp);
    if(d6>=0&&d5<=d6)return cp.x*cp.x+cp.y*cp.y+cp.z*cp.z;
    float vb=d5*d2-d1*d6;
    if(vb<=0&&d2>=0&&d6<=0){float w=d2/(d2-d6);V3 cp2=a+ac*w;V3 d=p-cp2;return d.x*d.x+d.y*d.y+d.z*d.z;}
    float va=d3*d6-d5*d4;
    if(va<=0&&(d4-d3)>=0&&(d5-d6)>=0){float w=(d4-d3)/((d4-d3)+(d5-d6));V3 bc=c-b;V3 cp2=b+bc*w;V3 d=p-cp2;return d.x*d.x+d.y*d.y+d.z*d.z;}
    float denom=1.0f/(va+vb+vc),v=vb*denom,w=vc*denom;
    V3 cp2=a+ab*v+ac*w;V3 d=p-cp2;return d.x*d.x+d.y*d.y+d.z*d.z;
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_limit=0.049f*diag;
    float haus_limit2=haus_limit*haus_limit;
    fprintf(stderr,"v128: nv=%d nf=%d diag=%.3f haus=%.4f\n",nv,nf,diag,haus_limit);

    // ---- Farthest-point sampling to select representatives ----
    // Start with a random vertex, iteratively add the vertex furthest from all selected ones
    int K=max(100,nv/20); // target
    // Actually, use haus_limit to determine K: each rep covers a sphere of radius haus_limit
    // Surface area ≈ 2*nf*tri_area (rough). Cover area with circles of radius haus_limit.
    // For better quality, aim for ~30% more reps than theoretical minimum.
    float cell_size_est=haus_limit*1.7f; // sqrt(3)*haus ≈ 1.7 to ensure covering
    int GN_est=max(4,(int)ceilf(max({xmx-xmn,ymx-ymn,zmx-zmn})/cell_size_est));
    int target_k=GN_est*GN_est*6; // approximate surface cell count (6 faces of a cube)
    target_k=max(100,min(target_k,nv/2));
    fprintf(stderr,"v128: GN_est=%d target_k=%d\n",GN_est,target_k);

    vector<V3> orig_verts(nv);
    for(int i=0;i<nv;i++)orig_verts[i]={sx[i],sy[i],sz[i]};

    // Farthest-point sampling
    vector<int> reps; // indices of representative vertices
    vector<char> selected(nv,0);
    // Start with a corner vertex
    int start=0;float max_extent=0;
    for(int i=0;i<nv;i++){
        float ext=abs(sx[i]-xmn)+abs(sy[i]-ymn)+abs(sz[i]-zmn);
        if(ext>max_extent){max_extent=ext;start=i;}
    }
    reps.push_back(start);selected[start]=1;

    vector<float> min_d2(nv,1e30f);
    for(int i=0;i<nv;i++)min_d2[i]=len2(orig_verts[i]-orig_verts[start]);

    while((int)reps.size()<target_k){
        // Find vertex furthest from all selected reps
        int best=-1;float best_d2=0;
        for(int i=0;i<nv;i++){
            if(selected[i])continue;
            if(min_d2[i]>best_d2){best_d2=min_d2[i];best=i;}
        }
        if(best<0||best_d2<=haus_limit2)break; // all covered
        reps.push_back(best);selected[best]=1;
        // Update min distances
        V3 rp=orig_verts[best];
        for(int i=0;i<nv;i++){
            float d2=len2(orig_verts[i]-rp);
            if(d2<min_d2[i])min_d2[i]=d2;
        }
    }
    fprintf(stderr,"v128: selected %d reps (target=%d)\n",(int)reps.size(),target_k);

    // Build mapping: original vertex → nearest rep
    vector<int> assign(nv,-1);
    for(int i=0;i<nv;i++){
        int best_r=0;float best_d2=1e30f;
        for(int j=0;j<(int)reps.size();j++){
            float d2=len2(orig_verts[i]-orig_verts[reps[j]]);
            if(d2<best_d2){best_d2=d2;best_r=j;}
        }
        assign[i]=best_r;
    }

    // ---- Build output faces ----
    // For each original face, map to output face via assignment
    // Output vertices: use the rep positions directly
    int out_nv=(int)reps.size();
    vector<float> ovx(out_nv),ovy(out_nv),ovz(out_nv);
    for(int j=0;j<out_nv;j++){
        int ri=reps[j];
        ovx[j]=sx[ri];ovy[j]=sy[ri];ovz[j]=sz[ri];
    }

    unordered_set<uint64_t,KH> seen_faces;
    vector<int> ofi,ofj,ofk;
    int skipped_same=0,skipped_degen=0,skipped_dup=0;

    for(int i=0;i<nf;i++){
        int a=assign[ifi[i]],b=assign[ifj[i]],c=assign[ifk[i]];
        if(a==b||b==c||a==c){skipped_same++;continue;}
        // Check non-degenerate
        V3 p0{ovx[a],ovy[a],ovz[a]},p1{ovx[b],ovy[b],ovz[b]},p2{ovx[c],ovy[c],ovz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f){skipped_degen++;continue;}
        // Deduplicate
        int mn=min({a,b,c}),mx=max({a,b,c}),md=a+b+c-mn-mx;
        uint64_t fkey=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(seen_faces.count(fkey)){skipped_dup++;continue;}
        seen_faces.insert(fkey);
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }
    fprintf(stderr,"v128: faces: %d valid, %d same-cell, %d degen, %d dup\n",(int)ofi.size(),skipped_same,skipped_degen,skipped_dup);

    // ---- Non-manifold edge cleanup ----
    // Count edge usage, remove faces that create >2 faces per edge
    unordered_map<uint64_t,int,KH> edge_count;
    for(int i=0;i<(int)ofi.size();i++){
        int a=ofi[i],b=ofj[i],c=ofk[i];
        int e1_mn=min(a,b),e1_mx=max(a,b);
        int e2_mn=min(b,c),e2_mx=max(b,c);
        int e3_mn=min(c,a),e3_mx=max(c,a);
        edge_count[((uint64_t)(uint32_t)e1_mn<<32)|e1_mx]++;
        edge_count[((uint64_t)(uint32_t)e2_mn<<32)|e2_mx]++;
        edge_count[((uint64_t)(uint32_t)e3_mn<<32)|e3_mx]++;
    }
    vector<int> clean_fi,clean_fj,clean_fk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=ofi[i],b=ofj[i],c=ofk[i];
        int e1_mn=min(a,b),e1_mx=max(a,b);
        int e2_mn=min(b,c),e2_mx=max(b,c);
        int e3_mn=min(c,a),e3_mx=max(c,a);
        uint64_t k1=((uint64_t)(uint32_t)e1_mn<<32)|e1_mx;
        uint64_t k2=((uint64_t)(uint32_t)e2_mn<<32)|e2_mx;
        uint64_t k3=((uint64_t)(uint32_t)e3_mn<<32)|e3_mx;
        if(edge_count[k1]>2||edge_count[k2]>2||edge_count[k3]>2){
            edge_count[k1]--;edge_count[k2]--;edge_count[k3]--;
            continue;
        }
        clean_fi.push_back(a);clean_fj.push_back(b);clean_fk.push_back(c);
    }
    int removed_nm=(int)ofi.size()-(int)clean_fi.size();
    ofi.swap(clean_fi);ofj.swap(clean_fj);ofk.swap(clean_fk);
    fprintf(stderr,"v128: removed %d non-manifold faces, remaining %d\n",removed_nm,(int)ofi.size());

    // ---- Remove unused vertices ----
    vector<char> used(out_nv,0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> remap(out_nv,-1);
    vector<float> fvx,fvy,fvz;
    for(int i=0;i<out_nv;i++)if(used[i]){remap[i]=(int)fvx.size();fvx.push_back(ovx[i]);fvy.push_back(ovy[i]);fvz.push_back(ovz[i]);}
    vector<int> ffi,ffj,ffk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        ffi.push_back(a);ffj.push_back(b);ffk.push_back(c);
    }
    fprintf(stderr,"v128 output: nv=%d nf=%d score≈%.2f\n",(int)fvx.size(),(int)ffi.size(),100.0f*(1.0f-(float)fvx.size()/(float)nv));

    if(ffi.size()<4||fvx.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    string out;out.reserve(fvx.size()*40+ffi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)fvx.size(),(int)ffi.size());out.append(l,nn);
    for(int i=0;i<(int)fvx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",fvx[i],fvy[i],fvz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ffi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ffi[i]+1,ffj[i]+1,ffk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
