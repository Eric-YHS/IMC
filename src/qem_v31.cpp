// IMC 2026 Solver v31 - Interior-Only Cell-Centered MC + Runtime Normal Fix
//
// CRITICAL FIX over v27: ONLY generate triangles from interior cells
// (outside[cell]==0). Exterior cells are SKIPPED. This ensures ALL
// triangles have normals pointing outward, since they're generated
// from the interior side only.
//
// Per-triangle normal verification: if normal points wrong way, flip.
//
// Compile: g++ -O3 -std=c++17 qem_v31.cpp -o qem_v31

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

static void doVoxelMC_v31(
    float*sx,float*sy,float*sz,int*sfi,int*sfj,int*sfk,
    int nv,int nf,double keep_ratio,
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

    int target_v = max(12, (int)(nv * keep_ratio));
    int r = max(4, min(250, (int)sqrtf((float)target_v / 3.0f)));

    float margin = diag * 0.02f;
    int rx=r, ry=r, rz=r;
    float cw=(dx+2*margin)/rx, ch=(dy+2*margin)/ry, cd=(dz+2*margin)/rz;
    float base_x=xmin-margin, base_y=ymin-margin, base_z=zmin-margin;

    int total_cells=rx*ry*rz;
    auto cell_idx=[&](int cx,int cy,int cz)->int{return (cx*ry+cy)*rz+cz;};

    // Mark surface cells
    vector<char> surf(total_cells,0);
    for(int i=0;i<nv;i++){
        int cx=(int)((sx[i]-xmin+margin)/cw),cy=(int)((sy[i]-ymin+margin)/ch),cz=(int)((sz[i]-zmin+margin)/cd);
        if(cx<0)cx=0;if(cx>=rx)cx=rx-1;if(cy<0)cy=0;if(cy>=ry)cy=ry-1;if(cz<0)cz=0;if(cz>=rz)cz=rz-1;
        surf[cell_idx(cx,cy,cz)]=1;
    }
    for(int fi=0;fi<nf;fi++){
        float vx[3]={sx[sfi[fi]],sx[sfj[fi]],sx[sfk[fi]]};
        float vy[3]={sy[sfi[fi]],sy[sfj[fi]],sy[sfk[fi]]};
        float vz[3]={sz[sfi[fi]],sz[sfj[fi]],sz[sfk[fi]]};
        int cmin[3]={rx,ry,rz},cmax[3]={-1,-1,-1};
        for(int k=0;k<3;k++){
            int cx=(int)((vx[k]-xmin+margin)/cw),cy=(int)((vy[k]-ymin+margin)/ch),cz=(int)((vz[k]-zmin+margin)/cd);
            if(cx<0)cx=0;if(cx>=rx)cx=rx-1;if(cy<0)cy=0;if(cy>=ry)cy=ry-1;if(cz<0)cz=0;if(cz>=rz)cz=rz-1;
            if(cx<cmin[0])cmin[0]=cx;if(cx>cmax[0])cmax[0]=cx;
            if(cy<cmin[1])cmin[1]=cy;if(cy>cmax[1])cmax[1]=cy;
            if(cz<cmin[2])cmin[2]=cz;if(cz>cmax[2])cmax[2]=cz;
        }
        for(int gx=cmin[0];gx<=cmax[0];gx++)
            for(int gy=cmin[1];gy<=cmax[1];gy++)
                for(int gz=cmin[2];gz<=cmax[2];gz++)
                    surf[cell_idx(gx,gy,gz)]=1;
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

    // Helper: add face triangles with outward normal check
    struct I3{int a,b,c;};
    vector<I3> fout;
    vector<int> face_dirs; // which face direction: 0=+X,1=-X,2=+Y,3=-Y,4=+Z,5=-Z

    auto add_tri=[&](int v0,int v1,int v2,int face_dir){
        fout.push_back({v0,v1,v2});
        face_dirs.push_back(face_dir);
    };

    // For each INTERIOR cell, generate triangles on faces toward exterior
    for(int cx=0;cx<rx;cx++){
        for(int cy=0;cy<ry;cy++){
            for(int cz=0;cz<rz;cz++){
                int cidx=cell_idx(cx,cy,cz);
                if(outside[cidx])continue; // SKIP EXTERIOR CELLS — key fix!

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

                // +X face: only if neighbor is exterior or boundary
                if(gx1>=rx || outside[cell_idx(gx1,cy,cz)]){
                    bool e0=(c1!=c2),e1=(c2!=c6),e2=(c6!=c5),e3=(c5!=c1);
                    int cnt=(int)e0+(int)e1+(int)e2+(int)e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(1,gx1,gy0,gz0));
                        if(e1)ev.push_back(get_edge_mid(2,gx1,gy1,gz0));
                        if(e2)ev.push_back(get_edge_mid(1,gx1,gy0,gz1));
                        if(e3)ev.push_back(get_edge_mid(2,gx1,gy0,gz0));
                        if(cnt==2&&ev.size()==2){add_tri(cc_id,ev[0],ev[1],0);}
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[0],ev[1],0);add_tri(cc_id,ev[1],ev[2],0);}
                    }
                }
                // -X face
                if(gx0<=0 || outside[cell_idx(gx0-1,cy,cz)]){
                    bool e0=(c0!=c3),e1=(c3!=c7),e2=(c7!=c4),e3=(c4!=c0);
                    int cnt=(int)e0+(int)e1+(int)e2+(int)e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(1,gx0,gy0,gz0));
                        if(e1)ev.push_back(get_edge_mid(2,gx0,gy1,gz0));
                        if(e2)ev.push_back(get_edge_mid(1,gx0,gy0,gz1));
                        if(e3)ev.push_back(get_edge_mid(2,gx0,gy0,gz0));
                        if(cnt==2&&ev.size()==2){add_tri(cc_id,ev[1],ev[0],1);}
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[1],ev[0],1);add_tri(cc_id,ev[2],ev[1],1);}
                    }
                }
                // +Y face
                if(gy1>=ry || outside[cell_idx(cx,gy1,cz)]){
                    bool e0=(c3!=c2),e1=(c2!=c6),e2=(c6!=c7),e3=(c7!=c3);
                    int cnt=(int)e0+(int)e1+(int)e2+(int)e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(0,gx0,gy1,gz0));
                        if(e1)ev.push_back(get_edge_mid(2,gx1,gy1,gz0));
                        if(e2)ev.push_back(get_edge_mid(0,gx1,gy1,gz1));
                        if(e3)ev.push_back(get_edge_mid(2,gx0,gy1,gz0));
                        if(cnt==2&&ev.size()==2){add_tri(cc_id,ev[0],ev[1],2);}
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[0],ev[1],2);add_tri(cc_id,ev[1],ev[2],2);}
                    }
                }
                // -Y face
                if(gy0<=0 || outside[cell_idx(cx,gy0-1,cz)]){
                    bool e0=(c0!=c1),e1=(c1!=c5),e2=(c5!=c4),e3=(c4!=c0);
                    int cnt=(int)e0+(int)e1+(int)e2+(int)e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(0,gx0,gy0,gz0));
                        if(e1)ev.push_back(get_edge_mid(2,gx1,gy0,gz0));
                        if(e2)ev.push_back(get_edge_mid(0,gx1,gy0,gz1));
                        if(e3)ev.push_back(get_edge_mid(2,gx0,gy0,gz0));
                        if(cnt==2&&ev.size()==2){add_tri(cc_id,ev[1],ev[0],3);}
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[1],ev[0],3);add_tri(cc_id,ev[2],ev[1],3);}
                    }
                }
                // +Z face
                if(gz1>=rz || outside[cell_idx(cx,cy,gz1)]){
                    bool e0=(c4!=c5),e1=(c5!=c6),e2=(c6!=c7),e3=(c7!=c4);
                    int cnt=(int)e0+(int)e1+(int)e2+(int)e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(0,gx0,gy0,gz1));
                        if(e1)ev.push_back(get_edge_mid(1,gx1,gy0,gz1));
                        if(e2)ev.push_back(get_edge_mid(0,gx1,gy1,gz1));
                        if(e3)ev.push_back(get_edge_mid(1,gx0,gy0,gz1));
                        if(cnt==2&&ev.size()==2){add_tri(cc_id,ev[0],ev[1],4);}
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[0],ev[1],4);add_tri(cc_id,ev[1],ev[2],4);}
                    }
                }
                // -Z face
                if(gz0<=0 || outside[cell_idx(cx,cy,gz0-1)]){
                    bool e0=(c0!=c1),e1=(c1!=c2),e2=(c2!=c3),e3=(c3!=c0);
                    int cnt=(int)e0+(int)e1+(int)e2+(int)e3;
                    if(cnt>=2){
                        vector<int> ev;
                        if(e0)ev.push_back(get_edge_mid(0,gx0,gy0,gz0));
                        if(e1)ev.push_back(get_edge_mid(1,gx1,gy0,gz0));
                        if(e2)ev.push_back(get_edge_mid(0,gx1,gy1,gz0));
                        if(e3)ev.push_back(get_edge_mid(1,gx0,gy0,gz0));
                        if(cnt==2&&ev.size()==2){add_tri(cc_id,ev[1],ev[0],5);}
                        else if(cnt==4&&ev.size()==4){add_tri(cc_id,ev[1],ev[0],5);add_tri(cc_id,ev[2],ev[1],5);}
                    }
                }
            }
        }
    }

    // Build face arrays, keeping face_dirs in sync with ofi/ofj/ofk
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

    // Fix normals per-triangle using face direction
    {
        V3 face_outward[6]={
            {1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}
        };
        for(int i=0;i<(int)ofi.size();i++){
            V3 v0{ovx[ofi[i]],ovy[ofi[i]],ovz[ofi[i]]};
            V3 v1{ovx[ofj[i]],ovy[ofj[i]],ovz[ofj[i]]};
            V3 v2{ovx[ofk[i]],ovy[ofk[i]],ovz[ofk[i]]};
            V3 n=cross(v1-v0,v2-v0);
            int fd=face_dirs[i];
            if(dot(n,face_outward[fd])<0){swap(ofj[i],ofk[i]);}
        }
    }

    // Cleanup: remove degenerate, duplicates, orphans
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
            if(a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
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

    double keep_ratio;
    if(nv>500000)       keep_ratio=0.006;
    else if(nv>100000)  keep_ratio=0.010;
    else if(nv>10000)   keep_ratio=0.030;
    else if(nv>5000)    keep_ratio=0.050;
    else if(nv>1000)    keep_ratio=0.080;
    else if(nv>100)     keep_ratio=0.25;
    else                keep_ratio=0.55;

    vector<float> ovx,ovy,ovz;vector<int> ofi,ofj,ofk;
    doVoxelMC_v31(sx,sy,sz,fi,fj,fk,nv,nf,keep_ratio,ovx,ovy,ovz,ofi,ofj,ofk);

    if(ofi.empty()){
        printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");
        return 0;
    }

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
