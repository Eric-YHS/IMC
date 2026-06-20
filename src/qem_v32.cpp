// IMC 2026 v32 - High-Resolution MC + QEM hybrid
//
// v31 problem: grid too coarse → geometric deviation too high
// Fix: much finer grid resolution + fast face marking via vertex-only
// Strategy: MC at high resolution to get ~50-80% compression, SSIM ≥ 0.9
//
// Resolution formula: r = cbrt(nv * K) where K controls vertex budget
//   K=0.5: tight budget, K=2.0: generous budget
//   Using K=1.5 as default
//
// Compile: g++ -O3 -std=c++17 qem_v32.cpp -o qem_v32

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
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}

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

static void doVoxelMC_v32(
    float*sx,float*sy,float*sz,int*sfi,int*sfj,int*sfk,
    int nv,int nf,int r,
    vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
    vector<int>&ofi,vector<int>&ofj,vector<int>&ofk)
{
    // AABB
    float xmin=sx[0],xmax=sx[0],ymin=sy[0],ymax=sy[0],zmin=sz[0],zmax=sz[0];
    for(int i=1;i<nv;i++){
        if(sx[i]<xmin)xmin=sx[i];if(sx[i]>xmax)xmax=sx[i];
        if(sy[i]<ymin)ymin=sy[i];if(sy[i]>ymax)ymax=sy[i];
        if(sz[i]<zmin)zmin=sz[i];if(sz[i]>zmax)zmax=sz[i];
    }
    float dx=max(xmax-xmin,1e-10f),dy=max(ymax-ymin,1e-10f),dz=max(zmax-zmin,1e-10f);
    float diag=sqrtf(dx*dx+dy*dy+dz*dz);
    float margin=diag*0.02f;

    int rx=r,ry=r,rz=r;
    float cw=(dx+2*margin)/rx,ch=(dy+2*margin)/ry,cd=(dz+2*margin)/rz;
    float base_x=xmin-margin,base_y=ymin-margin,base_z=zmin-margin;

    int total_cells=rx*ry*rz;
    auto cell_idx=[&](int cx,int cy,int cz)->int{return (cx*ry+cy)*rz+cz;};

    // Mark surface cells — vertex + edge DDA for speed & correctness
    vector<char> surf(total_cells,0);
    auto mark_cell=[&](int cx,int cy,int cz){
        if((uint32_t)cx<(uint32_t)rx&&(uint32_t)cy<(uint32_t)ry&&(uint32_t)cz<(uint32_t)rz)
            surf[cell_idx(cx,cy,cz)]=1;
    };

    // Mark vertex cells
    for(int i=0;i<nv;i++){
        int cx=(int)((sx[i]-xmin+margin)/cw),cy=(int)((sy[i]-ymin+margin)/ch),cz=(int)((sz[i]-zmin+margin)/cd);
        mark_cell(cx,cy,cz);
    }

    // Mark edge cells via DDA
    for(int i=0;i<nf;i++){
        int a=sfi[i],b=sfj[i],c=sfk[i];
        float vx[3]={sx[a],sx[b],sx[c]},vy[3]={sy[a],sy[b],sy[c]},vz[3]={sz[a],sz[b],sz[c]};
        for(int e=0;e<3;e++){
            int v0=e,v1=(e+1)%3;
            float x0=vx[v0],y0=vy[v0],z0=vz[v0];
            float x1=vx[v1],y1=vy[v1],z1=vz[v1];
            float edx=x1-x0,edy=y1-y0,edz=z1-z0;
            float elen=sqrtf(edx*edx+edy*edy+edz*edz);
            if(elen<1e-10f)continue;
            int steps=max(1,(int)(elen/min(min(cw,ch),cd)*1.5f));
            for(int s=0;s<=steps;s++){
                float t=(float)s/(float)steps;
                float px=x0+edx*t,py=y0+edy*t,pz=z0+edz*t;
                int cx=(int)((px-xmin+margin)/cw),cy=(int)((py-ymin+margin)/ch),cz=(int)((pz-zmin+margin)/cd);
                mark_cell(cx,cy,cz);
            }
        }
    }

    // Flood fill → mark EXTERIOR cells
    vector<char> outside(total_cells,0);
    vector<int> q;q.reserve(total_cells);
    for(int gx=0;gx<rx;gx++)for(int gy=0;gy<ry;gy++){
        if(!surf[cell_idx(gx,gy,0)]){outside[cell_idx(gx,gy,0)]=1;q.push_back(gx);q.push_back(gy);q.push_back(0);}
        if(!surf[cell_idx(gx,gy,rz-1)]){outside[cell_idx(gx,gy,rz-1)]=1;q.push_back(gx);q.push_back(gy);q.push_back(rz-1);}
    }
    for(int gx=0;gx<rx;gx++)for(int gz=0;gz<rz;gz++){
        if(!surf[cell_idx(gx,0,gz)]){outside[cell_idx(gx,0,gz)]=1;q.push_back(gx);q.push_back(0);q.push_back(gz);}
        if(!surf[cell_idx(gx,ry-1,gz)]){outside[cell_idx(gx,ry-1,gz)]=1;q.push_back(gx);q.push_back(ry-1);q.push_back(gz);}
    }
    for(int gy=0;gy<ry;gy++)for(int gz=0;gz<rz;gz++){
        if(!surf[cell_idx(0,gy,gz)]){outside[cell_idx(0,gy,gz)]=1;q.push_back(0);q.push_back(gy);q.push_back(gz);}
        if(!surf[cell_idx(rx-1,gy,gz)]){outside[cell_idx(rx-1,gy,gz)]=1;q.push_back(rx-1);q.push_back(gy);q.push_back(gz);}
    }
    for(int i=0;i<(int)q.size();i+=3){
        int gx=q[i],gy=q[i+1],gz=q[i+2];
        static const int nb[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
        for(int k=0;k<6;k++){
            int nx=gx+nb[k][0],ny=gy+nb[k][1],nz=gz+nb[k][2];
            if(nx<0||nx>=rx||ny<0||ny>=ry||nz<0||nz>=rz)continue;
            int idx=cell_idx(nx,ny,nz);
            if(!surf[idx]&&!outside[idx]){outside[idx]=1;q.push_back(nx);q.push_back(ny);q.push_back(nz);}
        }
    }

    // Count interior cells for vertex budget estimate
    int n_interior=0;
    for(int i=0;i<total_cells;i++)if(!outside[i])n_interior++;

    // Corner classification
    auto corner_inside=[&](int gx,int gy,int gz)->bool{
        for(int dx=0;dx<=1;dx++){
            int cx=gx-1+dx;if(cx<0||cx>=rx)continue;
            for(int dy=0;dy<=1;dy++){
                int cy=gy-1+dy;if(cy<0||cy>=ry)continue;
                for(int dz=0;dz<=1;dz++){
                    int cz=gz-1+dz;if(cz<0||cz>=rz)continue;
                    if(!outside[cell_idx(cx,cy,cz)])return true;
                }
            }
        }
        return false;
    };

    // Edge midpoint vertex hash
    struct KeyHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
    unordered_map<uint64_t,int,KeyHash> edge_verts;

    auto get_edge_mid=[&](int dir,int gx,int gy,int gz)->int{
        uint64_t key=((uint64_t)dir<<60)|((uint64_t)(uint32_t)gx<<40)|((uint64_t)(uint32_t)gy<<20)|(uint32_t)gz;
        auto it=edge_verts.find(key);
        if(it!=edge_verts.end())return it->second;
        float px,py,pz;
        if(dir==0){px=base_x+(gx+0.5f)*cw;py=base_y+gy*ch;pz=base_z+gz*cd;}
        else if(dir==1){px=base_x+gx*cw;py=base_y+(gy+0.5f)*ch;pz=base_z+gz*cd;}
        else{px=base_x+gx*cw;py=base_y+gy*ch;pz=base_z+(gz+0.5f)*cd;}
        int id=(int)ovx.size();ovx.push_back(px);ovy.push_back(py);ovz.push_back(pz);
        edge_verts[key]=id;return id;
    };

    // Triangle output with face direction tagging
    struct I3{int a,b,c;};
    vector<I3> fout;vector<int> face_dirs;

    auto add_tri=[&](int v0,int v1,int v2,int face_dir){
        fout.push_back({v0,v1,v2});face_dirs.push_back(face_dir);
    };

    // Compute bounding box of surface cells for fast iteration
    int sx0=rx,sx1=0,sy0=ry,sy1=0,sz0=rz,sz1=0;
    for(int ci=0;ci<total_cells;ci++)if(surf[ci]){
        int cx=ci/(ry*rz),cy=(ci/rz)%ry,cz=ci%rz;
        if(cx<sx0)sx0=cx;if(cx>sx1)sx1=cx;
        if(cy<sy0)sy0=cy;if(cy>sy1)sy1=cy;
        if(cz<sz0)sz0=cz;if(cz>sz1)sz1=cz;
    }
    // Add 1-cell margin for MC corner propagation
    if(sx0>0)sx0--;if(sx1<rx-1)sx1++;
    if(sy0>0)sy0--;if(sy1<ry-1)sy1++;
    if(sz0>0)sz0--;if(sz1<rz-1)sz1++;

    // ===== Main MC loop: only INTERIOR cells in surface bounding box =====
    for(int cx=sx0;cx<=sx1;cx++){
        for(int cy=sy0;cy<=sy1;cy++){
            for(int cz=sz0;cz<=sz1;cz++){
                int cidx=cell_idx(cx,cy,cz);
                if(outside[cidx])continue; // SKIP EXTERIOR

                int gx0=cx,gy0=cy,gz0=cz,gx1=cx+1,gy1=cy+1,gz1=cz+1;

                int c0=corner_inside(gx0,gy0,gz0)?1:0;
                int c1=corner_inside(gx1,gy0,gz0)?1:0;
                int c2=corner_inside(gx1,gy1,gz0)?1:0;
                int c3=corner_inside(gx0,gy1,gz0)?1:0;
                int c4=corner_inside(gx0,gy0,gz1)?1:0;
                int c5=corner_inside(gx1,gy0,gz1)?1:0;
                int c6=corner_inside(gx1,gy1,gz1)?1:0;
                int c7=corner_inside(gx0,gy1,gz1)?1:0;

                int config=c0|(c1<<1)|(c2<<2)|(c3<<3)|(c4<<4)|(c5<<5)|(c6<<6)|(c7<<7);
                if(config==0||config==255)continue;

                float ccx=base_x+(cx+0.5f)*cw;
                float ccy=base_y+(cy+0.5f)*ch;
                float ccz=base_z+(cz+0.5f)*cd;
                int cc_id=(int)ovx.size();
                ovx.push_back(ccx);ovy.push_back(ccy);ovz.push_back(ccz);

                // +X face
                if(gx1>=rx||outside[cell_idx(gx1,cy,cz)]){
                    int e0=(c1!=c2),e1=(c2!=c6),e2=(c6!=c5),e3=(c5!=c1);
                    int cnt=e0+e1+e2+e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(1,gx1,gy0,gz0));
                        if(e1)ev.push_back(get_edge_mid(2,gx1,gy1,gz0));
                        if(e2)ev.push_back(get_edge_mid(1,gx1,gy0,gz1));
                        if(e3)ev.push_back(get_edge_mid(2,gx1,gy0,gz0));
                        if(cnt==2&&ev.size()==2)add_tri(cc_id,ev[0],ev[1],0);
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[0],ev[1],0);add_tri(cc_id,ev[1],ev[2],0);}
                    }
                }
                // -X face
                if(gx0<=0||outside[cell_idx(gx0-1,cy,cz)]){
                    int e0=(c0!=c3),e1=(c3!=c7),e2=(c7!=c4),e3=(c4!=c0);
                    int cnt=e0+e1+e2+e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(1,gx0,gy0,gz0));
                        if(e1)ev.push_back(get_edge_mid(2,gx0,gy1,gz0));
                        if(e2)ev.push_back(get_edge_mid(1,gx0,gy0,gz1));
                        if(e3)ev.push_back(get_edge_mid(2,gx0,gy0,gz0));
                        if(cnt==2&&ev.size()==2)add_tri(cc_id,ev[1],ev[0],1);
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[1],ev[0],1);add_tri(cc_id,ev[2],ev[1],1);}
                    }
                }
                // +Y face
                if(gy1>=ry||outside[cell_idx(cx,gy1,cz)]){
                    int e0=(c3!=c2),e1=(c2!=c6),e2=(c6!=c7),e3=(c7!=c3);
                    int cnt=e0+e1+e2+e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(0,gx0,gy1,gz0));
                        if(e1)ev.push_back(get_edge_mid(2,gx1,gy1,gz0));
                        if(e2)ev.push_back(get_edge_mid(0,gx1,gy1,gz1));
                        if(e3)ev.push_back(get_edge_mid(2,gx0,gy1,gz0));
                        if(cnt==2&&ev.size()==2)add_tri(cc_id,ev[0],ev[1],2);
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[0],ev[1],2);add_tri(cc_id,ev[1],ev[2],2);}
                    }
                }
                // -Y face
                if(gy0<=0||outside[cell_idx(cx,gy0-1,cz)]){
                    int e0=(c0!=c1),e1=(c1!=c5),e2=(c5!=c4),e3=(c4!=c0);
                    int cnt=e0+e1+e2+e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(0,gx0,gy0,gz0));
                        if(e1)ev.push_back(get_edge_mid(2,gx1,gy0,gz0));
                        if(e2)ev.push_back(get_edge_mid(0,gx1,gy0,gz1));
                        if(e3)ev.push_back(get_edge_mid(2,gx0,gy0,gz0));
                        if(cnt==2&&ev.size()==2)add_tri(cc_id,ev[1],ev[0],3);
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[1],ev[0],3);add_tri(cc_id,ev[2],ev[1],3);}
                    }
                }
                // +Z face
                if(gz1>=rz||outside[cell_idx(cx,cy,gz1)]){
                    int e0=(c4!=c5),e1=(c5!=c6),e2=(c6!=c7),e3=(c7!=c4);
                    int cnt=e0+e1+e2+e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(0,gx0,gy0,gz1));
                        if(e1)ev.push_back(get_edge_mid(1,gx1,gy0,gz1));
                        if(e2)ev.push_back(get_edge_mid(0,gx1,gy1,gz1));
                        if(e3)ev.push_back(get_edge_mid(1,gx0,gy0,gz1));
                        if(cnt==2&&ev.size()==2)add_tri(cc_id,ev[0],ev[1],4);
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[0],ev[1],4);add_tri(cc_id,ev[1],ev[2],4);}
                    }
                }
                // -Z face
                if(gz0<=0||outside[cell_idx(cx,cy,gz0-1)]){
                    int e0=(c0!=c1),e1=(c1!=c2),e2=(c2!=c3),e3=(c3!=c0);
                    int cnt=e0+e1+e2+e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(0,gx0,gy0,gz0));
                        if(e1)ev.push_back(get_edge_mid(1,gx1,gy0,gz0));
                        if(e2)ev.push_back(get_edge_mid(0,gx1,gy1,gz0));
                        if(e3)ev.push_back(get_edge_mid(1,gx0,gy0,gz0));
                        if(cnt==2&&ev.size()==2)add_tri(cc_id,ev[1],ev[0],5);
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[1],ev[0],5);add_tri(cc_id,ev[2],ev[1],5);}
                    }
                }
            }
        }
    }

    // Build face arrays with synced face_dirs
    {
        vector<int> fd_out;
        for(int i=0;i<(int)fout.size();i++){
            auto& f=fout[i];
            if(f.a==f.b||f.b==f.c||f.a==f.c)continue;
            ofi.push_back(f.a);ofj.push_back(f.b);ofk.push_back(f.c);
            fd_out.push_back(face_dirs[i]);
        }
        face_dirs.swap(fd_out);
    }

    // Fix normals per-triangle
    {
        V3 face_outward[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
        for(int i=0;i<(int)ofi.size();i++){
            V3 v0{ovx[ofi[i]],ovy[ofi[i]],ovz[ofi[i]]};
            V3 v1{ovx[ofj[i]],ovy[ofj[i]],ovz[ofj[i]]};
            V3 v2{ovx[ofk[i]],ovy[ofk[i]],ovz[ofk[i]]};
            V3 n=cross(v1-v0,v2-v0);
            int fd=face_dirs[i];
            if(dot(n,face_outward[fd])<0){swap(ofj[i],ofk[i]);}
        }
    }

    // Cleanup: remove degenerates, duplicates, orphans
    {
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            if(ofi[i]!=ofj[i]&&ofj[i]!=ofk[i]&&ofi[i]!=ofk[i]){
                V3 v0{ovx[ofi[i]],ovy[ofi[i]],ovz[ofi[i]]};
                V3 v1{ovx[ofj[i]],ovy[ofj[i]],ovz[ofj[i]]};
                V3 v2{ovx[ofk[i]],ovy[ofk[i]],ovz[ofk[i]]};
                if(len2(cross(v1-v0,v2-v0))>1e-30f){nfi.push_back(ofi[i]);nfj.push_back(ofj[i]);nfk.push_back(ofk[i]);}
            }
        }
        ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    }
    {
        struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
        unordered_set<uint64_t,PHash> seen;
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]}),md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
            uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
            if(!seen.count(key)){seen.insert(key);nfi.push_back(ofi[i]);nfj.push_back(ofj[i]);nfk.push_back(ofk[i]);}
        }
        ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    }
    {
        vector<char> used(ovx.size(),0);
        for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
        vector<int> remap(ovx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
            if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
        }
        ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    }
}

int main(){
    float*sx,*sy,*sz;int*fi,*fj,*fk;int nv,nf;
    load(sx,sy,sz,fi,fj,fk,nv,nf);
    if(nv<=4){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    // Resolution targeting ~85% compression (keep ~15%):
    // MC vertices ≈ 2π * r^2 for sphere-like meshes
    // Target: 2π * r^2 = nv * keep_ratio → r = sqrt(nv * keep / (2π))
    // keep adapts: larger meshes get more aggressive compression
    double keep=0.15;
    if(nv>500000) keep=0.07;
    else if(nv>100000) keep=0.10;
    else if(nv>10000) keep=0.13;
    else if(nv>1000) keep=0.18;
    int r=max(24,min(200,(int)ceil(sqrt((double)nv*keep/(2.0*3.1415926535)))));

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    doVoxelMC_v32(sx,sy,sz,fi,fj,fk,nv,nf,r,ovx,ovy,ovz,ofi,ofj,ofk);

    // If MC produced nothing or too little, fallback to full mesh
    if(ofi.size()<4){
        string out;char l[96];int n=snprintf(l,sizeof l,"%d %d\n",nv,nf);out.append(l,n);
        for(int i=0;i<nv;i++){n=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);out.append(l,n);}
        for(int i=0;i<nf;i++){n=snprintf(l,sizeof l,"f %d %d %d\n",fi[i]+1,fj[i]+1,fk[i]+1);out.append(l,n);}
        fwrite(out.data(),1,out.size(),stdout);return 0;
    }

    // Final cleanup
    {
        vector<char> used(ovx.size(),0);
        for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
        vector<int> remap(ovx.size(),-1);vector<float> nvx,nvy,nvz;
        for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
            if(a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
        }
        ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    }

    // Remove zero-area faces final pass
    {
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            V3 v0{ovx[ofi[i]],ovy[ofi[i]],ovz[ofi[i]]};
            V3 v1{ovx[ofj[i]],ovy[ofj[i]],ovz[ofj[i]]};
            V3 v2{ovx[ofk[i]],ovy[ofk[i]],ovz[ofk[i]]};
            if(len2(cross(v1-v0,v2-v0))>1e-30f){nfi.push_back(ofi[i]);nfj.push_back(ofj[i]);nfk.push_back(ofk[i]);}
        }
        ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    }

    // Deduplicate final pass
    {
        struct PHash{size_t operator()(uint64_t x)const{return(size_t)(x^(x>>33));}};
        unordered_set<uint64_t,PHash> seen;
        vector<int> nfi,nfj,nfk;
        for(int i=0;i<(int)ofi.size();i++){
            int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]}),md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
            uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
            if(!seen.count(key)){seen.insert(key);nfi.push_back(ofi[i]);nfj.push_back(ofj[i]);nfk.push_back(ofk[i]);}
        }
        ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    }

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){
        nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);
    }
    for(int i=0;i<(int)ofi.size();i++){
        nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);
    }
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
