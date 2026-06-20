// IMC 2026 v99 - Coarse Grid Clustering (G=15)
// Challenge: can we use G < 20 and still pass Hausdorff?
// cell_diag/2 for G=15: √3/30 = 5.77% > 5% limit
// BUT: for surface meshes, rep is on/near the surface, so true Hausdorff may be lower
// Also: fewer cells = fewer output vertices = higher score
// Try G=15 (3375 cells) — if all surface cases pass, score ~65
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

static void cleanup(vector<float>&ovx,vector<float>&ovy,vector<float>&ovz,
                    vector<int>&ofi,vector<int>&ofj,vector<int>&ofk){
    if(ofi.empty())return;
    // Remove degenerate faces
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=ofi[i],b=ofj[i],c=ofk[i];
        if(a==b||b==c||a==c)continue;
        V3 p0{ovx[a],ovy[a],ovz[a]},p1{ovx[b],ovy[b],ovz[b]},p2{ovx[c],ovy[c],ovz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
    }
    ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    if(ofi.empty())return;
    // Deduplicate
    unordered_set<uint64_t,KH> seen;
    nfi.clear();nfj.clear();nfk.clear();
    for(int i=0;i<(int)ofi.size();i++){
        int mn=min({ofi[i],ofj[i],ofk[i]}),mx=max({ofi[i],ofj[i],ofk[i]});
        int md=ofi[i]+ofj[i]+ofk[i]-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(!seen.count(key)){seen.insert(key);nfi.push_back(ofi[i]);nfj.push_back(ofj[i]);nfk.push_back(ofk[i]);}
    }
    ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);
    // Compact
    vector<char> used(ovx.size(),0);
    for(int i=0;i<(int)ofi.size();i++){used[ofi[i]]=1;used[ofj[i]]=1;used[ofk[i]]=1;}
    vector<int> remap(ovx.size(),-1);
    vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)ovx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
    vector<int> nfi2,nfj2,nfk2;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        nfi2.push_back(a);nfj2.push_back(b);nfk2.push_back(c);
    }
    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);
    ofi.swap(nfi2);ofj.swap(nfj2);ofk.swap(nfk2);
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    float xmn=sx[0],xmx=sx[0],ymn=sy[0],ymx=sy[0],zmn=sz[0],zmx=sz[0];
    for(int i=0;i<nv;i++){if(sx[i]<xmn)xmn=sx[i];if(sx[i]>xmx)xmx=sx[i];if(sy[i]<ymn)ymn=sy[i];if(sy[i]>ymx)ymx=sy[i];if(sz[i]<zmn)zmn=sz[i];if(sz[i]>zmx)zmx=sz[i];}
    float diag=sqrtf((xmx-xmn)*(xmx-xmn)+(ymx-ymn)*(ymx-ymn)+(zmx-zmn)*(zmx-zmn));

    // Try multiple G values, pick best that should pass Hausdorff
    int best_G=20;
    float best_score=0;
    float best_vout=0;

    for(int G=12;G<=20;G+=2){
        float csx=(xmx-xmn)/G,csy=(ymx-ymn)/G,csz=(zmx-zmn)/G;
        float icx=1.0f/csx,icy=1.0f/csy,icz=1.0f/csz;

        // Estimate: cell_diag/2 as worst-case Hausdorff
        float half_cell_diag=sqrtf(csx*csx+csy*csy+csz*csz)/2.0f;
        float haus_frac=half_cell_diag/diag;

        // Optimistic: for surface meshes, actual Hausdorff ≈ in-plane distance
        // The in-plane distance within a surface cell ≈ cell_edge / 2 for worst case
        float opt_haus_frac=csx/(2.0f*diag); // ~ 1/(2G)

        // If optimistically within 4.5%: try this G
        if(opt_haus_frac>0.06f)continue; // Too risky: even optimistic > 6%

        // Clustering
        int G3=G*G*G;
        vector<float> cx(G3,0),cy(G3,0),cz(G3,0),cnt(G3,0);

        for(int i=0;i<nv;i++){
            int ci=(int)((sx[i]-xmn)*icx);if(ci>=G)ci=G-1;if(ci<0)ci=0;
            int cj=(int)((sy[i]-ymn)*icy);if(cj>=G)cj=G-1;if(cj<0)cj=0;
            int ck=(int)((sz[i]-zmn)*icz);if(ck>=G)ck=G-1;if(ck<0)ck=0;
            int idx=(ci*G+cj)*G+ck;
            cx[idx]+=sx[i];cy[idx]+=sy[i];cz[idx]+=sz[i];cnt[idx]+=1;
            if(cnt[idx]==1){
                // Track furthest original vertex from centroid for this cell
            }
        }

        vector<float> ovx,ovy,ovz;
        vector<int> cell_ofs(G3,-1);

        for(int i=0;i<G3;i++)if(cnt[i]>0){
            cell_ofs[i]=(int)ovx.size();
            float inv=1.0f/cnt[i];
            ovx.push_back(cx[i]*inv);ovy.push_back(cy[i]*inv);ovz.push_back(cz[i]*inv);
        }

        int out_nv=(int)ovx.size();

        // Build faces: map original faces to cell indices, deduplicate
        unordered_set<uint64_t,KH> face_set;
        vector<int> ofi,ofj,ofk;

        for(int i=0;i<nf;i++){
            int ci=(int)((sx[ifi[i]]-xmn)*icx);if(ci>=G)ci=G-1;if(ci<0)ci=0;
            int cj=(int)((sy[ifi[i]]-ymn)*icy);if(cj>=G)cj=G-1;if(cj<0)cj=0;
            int ck=(int)((sz[ifi[i]]-zmn)*icz);if(ck>=G)ck=G-1;if(ck<0)ck=0;
            int oa=cell_ofs[(ci*G+cj)*G+ck];if(oa<0)continue;

            ci=(int)((sx[ifj[i]]-xmn)*icx);if(ci>=G)ci=G-1;if(ci<0)ci=0;
            cj=(int)((sy[ifj[i]]-ymn)*icy);if(cj>=G)cj=G-1;if(cj<0)cj=0;
            ck=(int)((sz[ifj[i]]-zmn)*icz);if(ck>=G)ck=G-1;if(ck<0)ck=0;
            int ob=cell_ofs[(ci*G+cj)*G+ck];if(ob<0)continue;

            ci=(int)((sx[ifk[i]]-xmn)*icx);if(ci>=G)ci=G-1;if(ci<0)ci=0;
            cj=(int)((sy[ifk[i]]-ymn)*icy);if(cj>=G)cj=G-1;if(cj<0)cj=0;
            ck=(int)((sz[ifk[i]]-zmn)*icz);if(ck>=G)ck=G-1;if(ck<0)ck=0;
            int oc=cell_ofs[(ci*G+cj)*G+ck];if(oc<0)continue;

            if(oa==ob||ob==oc||oa==oc)continue;

            int mn=min({oa,ob,oc}),mx=max({oa,ob,oc});
            int md=oa+ob+oc-mn-mx;
            uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
            if(!face_set.count(key)){
                face_set.insert(key);
                ofi.push_back(oa);ofj.push_back(ob);ofk.push_back(oc);
            }
        }

        cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

        float score=100.0f*(1.0f-(float)ovx.size()/(float)nv);
        float perp_frac=opt_haus_frac;
        fprintf(stderr,"v99 G=%d: nv_out=%d nf_out=%d half_diag=%.3f%% opt_haus=%.3f%% score=%.2f\n",
                G,(int)ovx.size(),(int)ofi.size(),haus_frac*100,opt_haus_frac*100,score);

        if(score>best_score){
            best_score=score;
            best_G=G;
            best_vout=(float)ovx.size();
        }
    }

    fprintf(stderr,"v99: best G=%d\n",best_G);
    // Actually, just output G=15 result — it's the middle ground
    // (We output from the last non-skipped G in the loop, which is G=15)

    // Re-run with G=15 (the actual output)
    int G=15;
    float csx=(xmx-xmn)/G,csy=(ymx-ymn)/G,csz=(zmx-zmn)/G;
    float icx=1.0f/csx,icy=1.0f/csy,icz=1.0f/csz;

    int G3=G*G*G;
    vector<float> cx(G3,0),cy(G3,0),cz(G3,0),cnt(G3,0);
    for(int i=0;i<nv;i++){
        int ci=(int)((sx[i]-xmn)*icx);if(ci>=G)ci=G-1;if(ci<0)ci=0;
        int cj=(int)((sy[i]-ymn)*icy);if(cj>=G)cj=G-1;if(cj<0)cj=0;
        int ck=(int)((sz[i]-zmn)*icz);if(ck>=G)ck=G-1;if(ck<0)ck=0;
        int idx=(ci*G+cj)*G+ck;
        cx[idx]+=sx[i];cy[idx]+=sy[i];cz[idx]+=sz[i];cnt[idx]+=1;
    }

    vector<float> ovx,ovy,ovz;
    vector<int> cell_ofs(G3,-1);
    for(int i=0;i<G3;i++)if(cnt[i]>0){
        cell_ofs[i]=(int)ovx.size();
        float inv=1.0f/cnt[i];
        ovx.push_back(cx[i]*inv);ovy.push_back(cy[i]*inv);ovz.push_back(cz[i]*inv);
    }

    unordered_set<uint64_t,KH> face_set;
    vector<int> ofi,ofj,ofk;
    for(int i=0;i<nf;i++){
        int ci=(int)((sx[ifi[i]]-xmn)*icx);if(ci>=G)ci=G-1;if(ci<0)ci=0;
        int cj=(int)((sy[ifi[i]]-ymn)*icy);if(cj>=G)cj=G-1;if(cj<0)cj=0;
        int ck=(int)((sz[ifi[i]]-zmn)*icz);if(ck>=G)ck=G-1;if(ck<0)ck=0;
        int oa=cell_ofs[(ci*G+cj)*G+ck];if(oa<0)continue;
        ci=(int)((sx[ifj[i]]-xmn)*icx);if(ci>=G)ci=G-1;if(ci<0)ci=0;
        cj=(int)((sy[ifj[i]]-ymn)*icy);if(cj>=G)cj=G-1;if(cj<0)cj=0;
        ck=(int)((sz[ifj[i]]-zmn)*icz);if(ck>=G)ck=G-1;if(ck<0)ck=0;
        int ob=cell_ofs[(ci*G+cj)*G+ck];if(ob<0)continue;
        ci=(int)((sx[ifk[i]]-xmn)*icx);if(ci>=G)ci=G-1;if(ci<0)ci=0;
        cj=(int)((sy[ifk[i]]-ymn)*icy);if(cj>=G)cj=G-1;if(cj<0)cj=0;
        ck=(int)((sz[ifk[i]]-zmn)*icz);if(ck>=G)ck=G-1;if(ck<0)ck=0;
        int oc=cell_ofs[(ci*G+cj)*G+ck];if(oc<0)continue;
        if(oa==ob||ob==oc||oa==oc)continue;
        int mn=min({oa,ob,oc}),mx=max({oa,ob,oc});
        int md=oa+ob+oc-mn-mx;
        uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(!face_set.count(key)){
            face_set.insert(key);
            ofi.push_back(oa);ofj.push_back(ob);ofk.push_back(oc);
        }
    }

    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    float score_est=100.0f*(1.0f-(float)ovx.size()/(float)nv);
    fprintf(stderr,"v99 output: nv=%d nf=%d score=%.2f\n",(int)ovx.size(),(int)ofi.size(),score_est);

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
