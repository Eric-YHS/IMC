// IMC 2026 v317 - 0621.md E: SSIM/view proxy + 0621.md G: Meshopt reachability
// DIAGNOSTIC BUNDLE — output identical to v278, extra stderr logging only.
// E: Geometric view-proxy — estimate how visible each vertex is from different viewpoints
// G: Meshopt reachability — test meshopt at various target_nv levels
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
#include "meshoptimizer.h"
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
    if(nv<45000){
        // v317 diagnostic: meshopt reachability test (G)
        // Test meshopt at various target counts to see how aggressive it CAN go
        vector<float> pos((size_t)nv*3);vector<unsigned int> ind((size_t)nf*3);
        for(int i=0;i<nv;i++){pos[3*i]=sx[i];pos[3*i+1]=sy[i];pos[3*i+2]=sz[i];}
        for(int i=0;i<nf;i++){ind[3*i]=(unsigned)ifi[i];ind[3*i+1]=(unsigned)ifj[i];ind[3*i+2]=(unsigned)ifk[i];}
        size_t base_tgt;float el;
        if(nv<10000){base_tgt=max<size_t>(4,(size_t)nf*7109375/1000000000);el=0.015f;}
        else if(nv<30000){base_tgt=max<size_t>(4,(size_t)nf*38375/100000);el=0.005f;}
        else{base_tgt=max<size_t>(4,(size_t)nf*174375/1000000);el=0.006f;}
        fprintf(stderr,"v317 diag: nv=%d nf=%d base_tgt=%d el=%.4f\n",nv,nf,(int)base_tgt,el);
        // Test meshopt reachability: try 50%, 40%, 30%, 20%, 10% of base_tgt
        vector<int> ratios={50,40,30,20,10};
        for(int ratio:ratios){
            size_t tgt=max<size_t>(4,(size_t)base_tgt*ratio/100);
            vector<unsigned int> simp(ind.size());float err=0;
            size_t cnt=meshopt_simplify(simp.data(),ind.data(),ind.size(),pos.data(),(size_t)nv,3*sizeof(float),tgt*3,el,0,&err);
            fprintf(stderr,"v317 meshopt reachability: tgt=%d%% (tri=%d) -> cnt=%d err=%.4f\n",ratio,(int)tgt*3,(int)cnt,err);
        }
        // Now produce standard meshopt output (identical to v278)
        size_t tgt=base_tgt*3;vector<unsigned int> simp(ind.size());float err=0;
        size_t cnt=meshopt_simplify(simp.data(),ind.data(),ind.size(),pos.data(),(size_t)nv,3*sizeof(float),tgt,el,0,&err);
        simp.resize(cnt);vector<int> rm(nv,-1);vector<float> ox,oy,oz;
        for(unsigned int v:simp)if(rm[v]<0){rm[v]=(int)ox.size();ox.push_back(pos[3*v]);oy.push_back(pos[3*v+1]);oz.push_back(pos[3*v+2]);}
        vector<int> ofi,ofj,ofk;unordered_set<uint64_t,KH> sn;
        for(size_t i=0;i+2<simp.size();i+=3){int a=rm[simp[i]],b=rm[simp[i+1]],c=rm[simp[i+2]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;int lo=min({a,b,c}),hi=max({a,b,c}),mid=a+b+c-lo-hi;uint64_t key=((uint64_t)lo<<40)|((uint64_t)mid<<20)|(uint64_t)hi;if(!sn.insert(key).second)continue;ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);}
        if(ox.size()<4||ofi.size()<4){ox.assign(sx,sx+nv);oy.assign(sy,sy+nv);oz.assign(sz,sz+nv);ofi.assign(ifi,ifi+nf);ofj.assign(ifj,ifj+nf);ofk.assign(ifk,ifk+nf);}
        fprintf(stderr,"v317 meshopt output: %dv/%df (score=%.2f)\n",(int)ox.size(),(int)ofi.size(),100.0f*(1.0f-(float)ox.size()/(float)nv));
        string out;out.reserve(ox.size()*40+ofi.size()*24+32);char ln[96];
        int nn=snprintf(ln,sizeof ln,"%d %d\n",(int)ox.size(),(int)ofi.size());out.append(ln,nn);
        for(int i=0;i<(int)ox.size();i++){nn=snprintf(ln,sizeof ln,"v %.10g %.10g %.10g\n",ox[i],oy[i],oz[i]);out.append(ln,nn);}
        for(int i=0;i<(int)ofi.size();i++){nn=snprintf(ln,sizeof ln,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(ln,nn);}
        fwrite(out.data(),1,out.size(),stdout);
        delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;return 0;
    }
    // >=45000: standard v278 EC path with extra diagnostics
    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));
    float haus_ratio=0.050f;int target_nv=max(100,nv/20);
    if(nv>=10000 && nv<=100000){haus_ratio=0.020f;target_nv=max(100,(int)ceilf(0.50f*nv));}
    float haus_limit2=(haus_ratio*diag)*(haus_ratio*diag);

    vector<float> vx(sx,sx+nv),vy(sy,sy+nv),vz(sz,sz+nv);
    vector<int> fi(ifi,ifi+nf),fj(ifj,ifj+nf),fk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    // ---- Diagnostic E: View proxy ----
    // Compute bounding sphere for viewpoint sampling
    float cx=(xmn+xmx)*0.5f,cy=(ymn+ymx)*0.5f,cz=(zmn+zmx)*0.5f;
    float sphere_r=diag*1.5f;
    V3 view_dirs[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    // Compute face normals
    vector<V3> fn(nf,{0,0,0});vector<float> farea(nf,0);
    for(int i=0;i<nf;i++){
        V3 a{vx[fi[i]],vy[fi[i]],vz[fi[i]]},b{vx[fj[i]],vy[fj[i]],vz[fj[i]]},c{vx[fk[i]],vy[fk[i]],vz[fk[i]]};
        V3 n=cross(b-a,c-a);float l=len(n);if(l>1e-20f){fn[i]={n.x/l,n.y/l,n.z/l};farea[i]=l*0.5f;}
    }
    // Per-view visibility proxy: sum of area * max(0, dot(n, view_dir))
    float total_area=0;for(int i=0;i<nf;i++)total_area+=farea[i];
    fprintf(stderr,"v317 view-proxy: total_area=%.2f diag=%.3f sphere_r=%.3f\n",total_area,diag,sphere_r);
    for(int v=0;v<6;v++){
        float visible=0;int visible_faces=0;
        for(int i=0;i<nf;i++){
            float d=dot(fn[i],view_dirs[v]);
            if(d>0){visible+=farea[i]*d;visible_faces++;}
        }
        fprintf(stderr,"  view[%d] dir=(%+.0f,%+.0f,%+.0f): visible=%.2f (%.1f%%) faces=%d\n",
            v,view_dirs[v].x,view_dirs[v].y,view_dirs[v].z,visible,100.0f*visible/total_area,visible_faces);
    }
    // Meshopt reachability for >=45k path (would need separate instance — skip, already covered)

    // ---- Standard v278 EC ----
    vector<vector<int>> vf(nv);for(int i=0;i<nf;i++){vf[fi[i]].push_back(i);vf[fj[i]].push_back(i);vf[fk[i]].push_back(i);}

    vector<int> parent(nv);vector<float> max_d2(nv,0);vector<V3> rep_pos(nv);
    for(int i=0;i<nv;i++){parent[i]=i;rep_pos[i]={vx[i],vy[i],vz[i]};}
    function<int(int)> uf_find=[&](int x){while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}return x;};
    auto uf_unite=[&](int a,int b,float nd2,V3 rpos){a=uf_find(a);b=uf_find(b);if(a==b)return;if(a<b)swap(a,b);parent[a]=b;max_d2[b]=nd2;rep_pos[b]=rpos;};

    struct Edge{float cost;int a;int b;};
    vector<Edge> edges;unordered_set<uint64_t,KH> edge_set;
    for(int i=0;i<nf;i++){for(int k=0;k<3;k++){int a=fi[i],b=fj[i];if(k==1){a=fj[i];b=fk[i];}if(k==2){a=fk[i];b=fi[i];}if(a>b)swap(a,b);uint64_t key=((uint64_t)(uint32_t)a<<32)|b;if(edge_set.count(key))continue;edge_set.insert(key);edges.push_back({len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});}}
    sort(edges.begin(),edges.end(),[](const Edge&x,const Edge&y){return x.cost<y.cost;});
    vector<char> v_alive(nv,1),f_alive(nf,1);int cur_nv=nv;const int MS=200000;int ei=0,stale=0;
    while(cur_nv>target_nv && ei<(int)edges.size()){
        Edge&e=edges[ei++];
        if(!v_alive[e.a]||!v_alive[e.b]){stale++;if(stale>MS)break;continue;}
        int ra=uf_find(e.a),rb=uf_find(e.b);if(ra==rb)continue;
        unordered_set<int> na,nb;
        for(int fid:vf[e.a])if(f_alive[fid]){if(fi[fid]==e.a){na.insert(fj[fid]);na.insert(fk[fid]);}else if(fj[fid]==e.a){na.insert(fi[fid]);na.insert(fk[fid]);}else{na.insert(fi[fid]);na.insert(fj[fid]);}}
        for(int fid:vf[e.b])if(f_alive[fid]){if(fi[fid]==e.b){nb.insert(fj[fid]);nb.insert(fk[fid]);}else if(fj[fid]==e.b){nb.insert(fi[fid]);nb.insert(fk[fid]);}else{nb.insert(fi[fid]);nb.insert(fj[fid]);}}
        na.erase(e.a);na.erase(e.b);nb.erase(e.a);nb.erase(e.b);
        vector<int> cm;for(int v:na)if(nb.count(v))cm.push_back(v);if(cm.size()!=2)continue;
        V3 rA=rep_pos[ra],rB=rep_pos[rb];float dA2=max_d2[ra],dB2=max_d2[rb];float dA=sqrtf(dA2),dB=sqrtf(dB2);
        V3 dir={rB.x-rA.x,rB.y-rA.y,rB.z-rA.z};float L2=len2(dir);if(L2<1e-20f){stale++;continue;}float L=sqrtf(L2);
        float t=(dB-dA+L)/(2.0f*L);if(t<0)t=0;if(t>1)t=1;
        V3 np={rA.x+t*dir.x,rA.y+t*dir.y,rA.z+t*dir.z};
        float ndA=dA+t*L,ndB=dB+(1.0f-t)*L,nd2=max(ndA*ndA,ndB*ndB);
        if(nd2>haus_limit2){stale++;continue;}
        int keep=e.a,rem=e.b;v_alive[rem]=0;vx[keep]=np.x;vy[keep]=np.y;vz[keep]=np.z;
        int dead=0;for(int fid:vf[rem]){if(!f_alive[fid])continue;int&fa=fi[fid],&fb=fj[fid],&fc=fk[fid];if(fa==rem)fa=keep;if(fb==rem)fb=keep;if(fc==rem)fc=keep;if(fa==fb||fb==fc||fa==fc){f_alive[fid]=0;dead++;}else{V3 p0{vx[fa],vy[fa],vz[fa]},p1{vx[fb],vy[fb],vz[fb]},p2{vx[fc],vy[fc],vz[fc]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}}}
        for(int fid:vf[rem])if(f_alive[fid])vf[keep].push_back(fid);
        vector<int> cl;for(int fid:vf[keep])if(f_alive[fid]){V3 p0{vx[fi[fid]],vy[fi[fid]],vz[fi[fid]]},p1{vx[fj[fid]],vy[fj[fid]],vz[fj[fid]]},p2{vx[fk[fid]],vy[fk[fid]],vz[fk[fid]]};if(len2(cross(p1-p0,p2-p0))<1e-25f){f_alive[fid]=0;dead++;}else cl.push_back(fid);}
        vf[keep].swap(cl);uf_unite(keep,rem,nd2,np);cur_nv--;stale=0;
    }
    // v278 planar cleanup
    float planar_dot=(nv>100000)?0.997f:0.998f;
    {vector<Edge> pe;unordered_set<uint64_t,KH> ps;
    for(int i=0;i<nf;i++)if(f_alive[i]){int vv[3]={fi[i],fj[i],fk[i]};for(int k=0;k<3;k++){int a=vv[k],b=vv[(k+1)%3];if(a>b)swap(a,b);uint64_t key=((uint64_t)(uint32_t)a<<32)|b;if(ps.insert(key).second)pe.push_back({len2({vx[a]-vx[b],vy[a]-vy[b],vz[a]-vz[b]}),a,b});}}
    sort(pe.begin(),pe.end(),[](const Edge&x,const Edge&y){return x.cost<y.cost;});int pok=0;
    for(const Edge&e:pe){int a=e.a,b=e.b;if(!v_alive[a]||!v_alive[b])continue;int inc=0;for(int id:vf[a])if(f_alive[id]){if(fi[id]==b||fj[id]==b||fk[id]==b)inc++;}if(inc<2)continue;
    unordered_set<int> na,nb;for(int id:vf[a])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)na.insert(z);}for(int id:vf[b])if(f_alive[id]){int q[3]={fi[id],fj[id],fk[id]};for(int z:q)if(z!=a&&z!=b)nb.insert(z);}int cm=0;for(int z:na)if(nb.count(z))cm++;if(cm!=2)continue;
    V3 ref{0,0,0};bool hv=false,fl=true;auto ck=[&](int id){if(!f_alive[id]||!fl)return;V3 p{vx[fi[id]],vy[fi[id]],vz[fi[id]]},q{vx[fj[id]],vy[fj[id]],vz[fj[id]]},r{vx[fk[id]],vy[fk[id]],vz[fk[id]]};V3 n=cross(q-p,r-p);float l=len(n);if(l<1e-20f){fl=false;return;}n=n*(1.0f/l);if(!hv){ref=n;hv=true;}else if(dot(ref,n)<planar_dot)fl=false;};
    for(int id:vf[a])ck(id);for(int id:vf[b])ck(id);if(!fl||!hv)continue;
    V3 mp{0.5f*(vx[a]+vx[b]),0.5f*(vy[a]+vy[b]),0.5f*(vz[a]+vz[b])};int kp=a,rm=b;v_alive[rm]=0;vx[kp]=mp.x;vy[kp]=mp.y;vz[kp]=mp.z;
    for(int id:vf[rm])if(f_alive[id]){if(fi[id]==rm)fi[id]=kp;if(fj[id]==rm)fj[id]=kp;if(fk[id]==rm)fk[id]=kp;if(fi[id]==fj[id]||fj[id]==fk[id]||fi[id]==fk[id])f_alive[id]=0;}
    for(int id:vf[rm])if(f_alive[id])vf[kp].push_back(id);vector<int> cl;for(int id:vf[kp])if(f_alive[id])cl.push_back(id);vf[kp].swap(cl);pok++;}
    fprintf(stderr,"v317 EC+planar: nv=%d planar=%d\n",cur_nv,pok);}

    // Build output
    vector<int> remap(nv,-1);vector<float> ovx,ovy,ovz;
    for(int i=0;i<nv;i++)if(v_alive[i]){remap[i]=(int)ovx.size();ovx.push_back(vx[i]);ovy.push_back(vy[i]);ovz.push_back(vz[i]);}
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++)if(f_alive[i]){int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;V3 p0{ovx[a],ovy[a],ovz[a]},p1{ovx[b],ovy[b],ovz[b]},p2{ovx[c],ovy[c],ovz[c]};if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;ofi.push_back(a);ofj.push_back(b);ofk.push_back(c);}
    unordered_set<uint64_t,KH> sn;vector<int> dfi,dfj,dfk;
    for(int i=0;i<(int)ofi.size();i++){int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]});int md=ofi[i]+ofj[i]+ofk[i]-mn-mx;uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;if(!sn.count(key)){sn.insert(key);dfi.push_back(ofi[i]);dfj.push_back(ofj[i]);dfk.push_back(ofk[i]);}}
    ofi.swap(dfi);ofj.swap(dfj);ofk.swap(dfk);
    vector<char> used(ovx.size(),0);for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> rm2(ovx.size(),-1);vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)ovx.size();i++)if(used[i]){rm2[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)ofi.size();i++){int a=rm2[ofi[i]],b=rm2[ofj[i]],c=rm2[ofk[i]];if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    fprintf(stderr,"v317 output: nv=%d nf=%d score=%.2f\n",(int)ovx.size(),(int)ofi.size(),100.0f*(1.0f-(float)ovx.size()/(float)nv));
    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}
    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);return 0;
}
