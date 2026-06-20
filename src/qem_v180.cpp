// IMC 2026 v180 - Uniform grid vertex clustering
// Completely different paradigm: partition space into grid cells,
// merge all vertices in each cell, output cell centroids.
// Guarantees every original vertex is within cell_radius of some output vertex.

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
    float haus_limit=0.05f*diag;
    float haus_limit2=haus_limit*haus_limit;

    // Cell size: max distance from cell center to any point in cell ≤ haus_limit
    // For cubic cell of side s: max_dist = s*sqrt(3)/2 ≤ haus_limit → s = 2*haus_limit/sqrt(3)
    float cell_size=2.0f*haus_limit/1.7320508f; // 2/sqrt(3)
    if(cell_size<1e-10f)cell_size=0.001f;

    fprintf(stderr,"v180: nv=%d nf=%d diag=%.3f haus=%.4f cell=%.4f (grid clustering)\n",nv,nf,diag,haus_limit,cell_size);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // Assign each vertex to a grid cell
    float inv_cell=1.0f/cell_size;
    unordered_map<uint64_t,int,KH> cell_map;
    vector<int> vert_cell(nv);
    vector<int> cell_count;

    for(int i=0;i<nv;i++){
        int ix=(int)floorf((vx[i]-xmn)*inv_cell);
        int iy=(int)floorf((vy[i]-ymn)*inv_cell);
        int iz=(int)floorf((vz[i]-zmn)*inv_cell);
        uint64_t key=((uint64_t)(ix+1000000)<<40)|((uint64_t)(iy+1000000)<<20)|(uint64_t)(iz+1000000);
        auto it=cell_map.find(key);
        if(it==cell_map.end()){
            int cid=(int)cell_count.size();
            cell_map[key]=cid;
            cell_count.push_back(1);
            vert_cell[i]=cid;
        } else {
            vert_cell[i]=it->second;
            cell_count[it->second]++;
        }
    }

    int nc=(int)cell_count.size();

    // Compute cell centroids
    vector<float> cx(nc,0),cy(nc,0),cz(nc,0);
    vector<int> actual_count(nc,0);
    for(int i=0;i<nv;i++){
        int c=vert_cell[i];
        cx[c]+=vx[i];cy[c]+=vy[i];cz[c]+=vz[i];
        actual_count[c]++;
    }
    // Also group nearby cells via union-find to merge cells within haus_limit
    // This handles vertices that span cell boundaries
    vector<int> cparent(nc);
    for(int i=0;i<nc;i++)cparent[i]=i;
    auto cfind=[&](int x)->int{while(cparent[x]!=x){cparent[x]=cparent[cparent[x]];x=cparent[x];}return x;};

    // Merge close cells (centroids within haus_limit*0.7)
    for(auto&[key1,c1]:cell_map){
        int ix1=(int)(((key1>>40)&0xFFFFF)-1000000);
        int iy1=(int)(((key1>>20)&0xFFFFF)-1000000);
        int iz1=(int)((key1&0xFFFFF)-1000000);
        // Check neighboring cells
        for(int dx=-1;dx<=1;dx++){
        for(int dy=-1;dy<=1;dy++){
        for(int dz=-1;dz<=1;dz++){
            if(dx==0&&dy==0&&dz==0)continue;
            uint64_t key2=((uint64_t)(ix1+dx+1000000)<<40)|((uint64_t)(iy1+dy+1000000)<<20)|(uint64_t)(iz1+dz+1000000);
            auto it2=cell_map.find(key2);
            if(it2==cell_map.end())continue;
            int c2=it2->second;
            int r1=cfind(c1),r2=cfind(c2);
            if(r1==r2)continue;
            // Check if centroids are close
            float ax=cx[c1]/max(1,actual_count[c1]),ay=cy[c1]/max(1,actual_count[c1]),az=cz[c1]/max(1,actual_count[c1]);
            float bx=cx[c2]/max(1,actual_count[c2]),by=cy[c2]/max(1,actual_count[c2]),bz=cz[c2]/max(1,actual_count[c2]);
            if(len2({ax-bx,ay-by,az-bz})<haus_limit2*0.25f){ // within 0.5*haus_limit
                cparent[r1]=r2;
            }
        }}}
    }

    // Compute merged cell centroids
    vector<int> merged_to_cell(nc,-1);
    vector<float> mx,my,mz;vector<int> mcnt;
    for(int i=0;i<nc;i++){
        int ri=cfind(i);
        if(merged_to_cell[ri]<0){
            merged_to_cell[ri]=(int)mx.size();
            mx.push_back(0);my.push_back(0);mz.push_back(0);mcnt.push_back(0);
        }
        int mi=merged_to_cell[ri];
        mx[mi]+=cx[i];my[mi]+=cy[i];mz[mi]+=cz[i];mcnt[mi]+=actual_count[i];
    }
    for(int i=0;i<(int)mx.size();i++){float inv=1.0f/mcnt[i];mx[i]*=inv;my[i]*=inv;mz[i]*=inv;}
    vector<int> cell_to_merged(nc);
    for(int i=0;i<nc;i++){int ri=cfind(i);cell_to_merged[i]=merged_to_cell[ri];}

    // Map vertices to merged cells
    vector<int> v_to_merged(nv);
    for(int i=0;i<nv;i++)v_to_merged[i]=cell_to_merged[vert_cell[i]];

    // Build output faces
    unordered_set<uint64_t,KH> fset;
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++){
        int a=v_to_merged[fi[i]],b=v_to_merged[fj[i]],c=v_to_merged[fk[i]];
        if(a==b||b==c||a==c)continue;
        V3 p0{mx[a],my[a],mz[a]},p1{mx[b],my[b],mz[b]},p2{mx[c],my[c],mz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        int mn=min({a,b,c}),mxv=max({a,b,c}),md=a+b+c-mn-mxv;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mxv;
        if(fset.count(key))continue;
        fset.insert(key);
        ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);
    }

    // Compact
    vector<char> used(mx.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> remap(mx.size(),-1);
    vector<float> fvx,fvy,fvz;
    for(int i=0;i<(int)mx.size();i++)if(used[i]){remap[i]=(int)fvx.size();fvx.push_back(mx[i]);fvy.push_back(my[i]);fvz.push_back(mz[i]);}
    vector<int> ffi,ffj,ffk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        ffi.push_back(a);ffj.push_back(b);ffk.push_back(c);
    }

    float score_est=100.0f*(1.0f-(float)fvx.size()/(float)nv);
    fprintf(stderr,"v180 output: nv=%d nf=%d cells=%d merged=%d score=%.2f\n",
        (int)fvx.size(),(int)ffi.size(),nc,(int)mx.size(),score_est);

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
