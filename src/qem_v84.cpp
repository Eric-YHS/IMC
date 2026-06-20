// IMC 2026 v84 - QEM with DIRECT NM-edge check instead of Link Condition
// Key insight: Link Condition is too conservative. Instead, simulate each collapse
// and directly check if any edge in the 1-ring becomes non-manifold (>2 faces).
// This allows ALL collapses that don't create NM edges — much more permissive than LC.
// Runs on ORIGINAL mesh (no clustering) for maximum compression potential.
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
#include <queue>
#include <functional>
using namespace std;

struct V3{float x,y,z;};
inline V3 operator-(V3 a,V3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float len2(V3 v){return v.x*v.x+v.y*v.y+v.z*v.z;}
inline float dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}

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

// QEM: plane quadric with area weight
struct QM{
    float aa,ab,ac,ad, bb,bc,bd, cc,cd, dd;
    QM():aa(0),ab(0),ac(0),ad(0),bb(0),bc(0),bd(0),cc(0),cd(0),dd(0){}
    void add(float a,float b,float c,float d,float w=1){
        float wa=a*w,wb=b*w,wc=c*w,wd=d*w;
        aa+=wa*wa;ab+=wa*wb;ac+=wa*wc;ad+=wa*wd;
        bb+=wb*wb;bc+=wb*wc;bd+=wb*wd;
        cc+=wc*wc;cd+=wc*wd;dd+=wd*wd;
    }
    void merge(const QM&o){aa+=o.aa;ab+=o.ab;ac+=o.ac;ad+=o.ad;bb+=o.bb;bc+=o.bc;bd+=o.bd;cc+=o.cc;cd+=o.cd;dd+=o.dd;}
    float eval(V3 v)const{return aa*v.x*v.x+2*ab*v.x*v.y+2*ac*v.x*v.z+2*ad*v.x+bb*v.y*v.y+2*bc*v.y*v.z+2*bd*v.y+cc*v.z*v.z+2*cd*v.z+dd;}
};

static V3 qemSolve(const QM&q){
    float det=q.aa*(q.bb*q.cc-q.bc*q.bc)-q.ab*(q.ab*q.cc-q.ac*q.bc)+q.ac*(q.ab*q.bc-q.ac*q.bb);
    if(fabsf(det)<1e-30f)return{0,0,0};
    float d1=-q.ad*(q.bb*q.cc-q.bc*q.bc)+q.bd*(q.ab*q.cc-q.ac*q.bc)-q.cd*(q.ab*q.bc-q.ac*q.bb);
    float d2=q.aa*(-q.bd*q.cc+q.cd*q.bc)-q.ab*(-q.ad*q.cc+q.cd*q.ac)+q.ac*(-q.ad*q.bc+q.bd*q.ac);
    float d3=q.aa*(q.bb*(-q.cd)+q.bc*q.bd)-q.ab*(q.ab*(-q.cd)+q.ac*q.bd)+q.ac*(q.ab*q.bc-q.ac*q.bb);
    return {d1/det,d2/det,d3/det};
}

static void bfsNormals(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                        vector<int>&fi,vector<int>&fj,vector<int>&fk){
    int nf=(int)fi.size(),nv=(int)vx.size();if(nf==0)return;
    unordered_map<uint64_t,vector<int>,KH> ef;
    for(int i=0;i<nf;i++){int v[3]={fi[i],fj[i],fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];if(a>b)swap(a,b);
            ef[((uint64_t)(uint32_t)a<<32)|(uint32_t)b].push_back(i);}}
    vector<vector<int>> adj(nf),adj_dir(nf);
    for(int i=0;i<nf;i++){int v[3]={fi[i],fj[i],fk[i]};
        for(int k=0;k<3;k++){int a=v[k],b=v[(k+1)%3];int mn=min(a,b),mx=max(a,b);
            uint64_t key=((uint64_t)(uint32_t)mn<<32)|(uint32_t)mx;
            auto it=ef.find(key);int nb=-1;
            if(it!=ef.end()){for(int fid:it->second)if(fid!=i){nb=fid;break;}}
            adj[i].push_back(nb);
            if(nb>=0){int nv0=fi[nb],nv1=fj[nb],nv2=fk[nb];
                for(int nk=0;nk<3;nk++){int na=nv0,nb2=nv1;if(nk==1){na=nv1;nb2=nv2;}if(nk==2){na=nv2;nb2=nv0;}
                    if((na==a&&nb2==b)||(na==b&&nb2==a)){adj_dir[i].push_back((na==a&&nb2==b)?1:-1);break;}}}
            else{adj_dir[i].push_back(0);}}}
    vector<char> vis(nf,0);vector<int> q;q.reserve(nf);
    float best_z=-1e38f;int seed=-1;
    for(int i=0;i<nf;i++){float cz=(vz[fi[i]]+vz[fj[i]]+vz[fk[i]])/3.0f;if(cz>best_z){best_z=cz;seed=i;}}
    if(seed>=0){vis[seed]=1;q.push_back(seed);
        V3 v0{vx[fi[seed]],vy[fi[seed]],vz[fi[seed]]},v1{vx[fj[seed]],vy[fj[seed]],vz[fj[seed]]},v2{vx[fk[seed]],vy[fk[seed]],vz[fk[seed]]};
        if(cross(v1-v0,v2-v0).z<0){swap(fj[seed],fk[seed]);}}
    for(int qi=0;qi<(int)q.size();qi++){int f=q[qi];int v[3]={fi[f],fj[f],fk[f]};
        for(int k=0;k<3;k++){int nb=adj[f][k];if(nb<0||vis[nb])continue;vis[nb]=1;q.push_back(nb);
            if(adj_dir[f][k]==1){swap(fj[nb],fk[nb]);}}}
    float cx=0,cy=0,cz=0;for(int i=0;i<nv;i++){cx+=vx[i];cy+=vy[i];cz+=vz[i];}cx/=nv;cy/=nv;cz/=nv;
    for(int seed2=0;seed2<nf;seed2++){if(vis[seed2])continue;vis[seed2]=1;q.push_back(seed2);
        float fcx=(vx[fi[seed2]]+vx[fj[seed2]]+vx[fk[seed2]])/3,fcy=(vy[fi[seed2]]+vy[fj[seed2]]+vy[fk[seed2]])/3,fcz=(vz[fi[seed2]]+vz[fj[seed2]]+vz[fk[seed2]])/3;
        V3 v0{vx[fi[seed2]],vy[fi[seed2]],vz[fi[seed2]]},v1{vx[fj[seed2]],vy[fj[seed2]],vz[fj[seed2]]},v2{vx[fk[seed2]],vy[fk[seed2]],vz[fk[seed2]]};
        if(dot(cross(v1-v0,v2-v0),V3{cx-fcx,cy-fcy,cz-fcz})>0){swap(fj[seed2],fk[seed2]);}
        for(int qi2=(int)q.size()-1;qi2<(int)q.size();qi2++){int f2=q[qi2];int vv[3]={fi[f2],fj[f2],fk[f2]};
            for(int kk=0;kk<3;kk++){int nb2=adj[f2][kk];if(nb2<0||vis[nb2])continue;vis[nb2]=1;q.push_back(nb2);
                if(adj_dir[f2][kk]==1){swap(fj[nb2],fk[nb2]);}}}}
}

static void cleanup(vector<float>&vx,vector<float>&vy,vector<float>&vz,
                    vector<int>&fi,vector<int>&fj,vector<int>&fk){
    {vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int a=fi[i],b=fj[i],c=fk[i];
        if(a==b||b==c||a==c)continue;
        V3 p0{vx[a],vy[a],vz[a]},p1{vx[b],vy[b],vz[b]},p2{vx[c],vy[c],vz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    if(fi.empty())return;
    {unordered_set<uint64_t,KH> seen;vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int mn=min({fi[i],fj[i],fk[i]}),mx=max({fi[i],fj[i],fk[i]});
        int md=fi[i]+fj[i]+fk[i]-mn-mx;uint64_t key=((uint64_t)mn<<40)|((uint64_t)md<<20)|(uint64_t)mx;
        if(!seen.count(key)){seen.insert(key);nfi.push_back(fi[i]);nfj.push_back(fj[i]);nfk.push_back(fk[i]);}}
    fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
    {vector<char> used(vx.size(),0);for(int i=0;i<(int)fi.size();i++){used[fi[i]]=1;used[fj[i]]=1;used[fk[i]]=1;}
    vector<int> remap(vx.size(),-1);vector<float> nvx,nvy,nvz;
    for(int i=0;i<(int)vx.size();i++)if(used[i]){remap[i]=(int)nvx.size();nvx.push_back(vx[i]);nvy.push_back(vy[i]);nvz.push_back(vz[i]);}
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)fi.size();i++){int a=remap[fi[i]],b=remap[fj[i]],c=remap[fk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);}
    vx.swap(nvx);vy.swap(nvy);vz.swap(nvz);fi.swap(nfi);fj.swap(nfj);fk.swap(nfk);}
}

int main(){
    float*sx,*sy,*sz;int*ifi,*ifj,*ifk;int nv,nf;
    load(sx,sy,sz,ifi,ifj,ifk,nv,nf);
    if(nv<=6){printf("%d %d\n",nv,nf);for(int i=0;i<nv;i++)printf("v %.10g %.10g %.10g\n",sx[i],sy[i],sz[i]);for(int i=0;i<nf;i++)printf("f %d %d %d\n",ifi[i]+1,ifj[i]+1,ifk[i]+1);return 0;}

    // Copy to working arrays
    vector<float> ovx(sx,sx+nv),ovy(sy,sy+nv),ovz(sz,sz+nv);
    vector<int> ofi(ifi,ifi+nf),ofj(ifj,ifj+nf),ofk(ifk,ifk+nf);
    delete[] sx;delete[] sy;delete[] sz;delete[] ifi;delete[] ifj;delete[] ifk;

    int no=nv,mo=nf;

    // Build vertex-to-face adjacency
    vector<vector<int>> vf(no);
    for(int i=0;i<mo;i++){vf[ofi[i]].push_back(i);vf[ofj[i]].push_back(i);vf[ofk[i]].push_back(i);}

    // Build edge-to-face adjacency for fast NM checking
    unordered_map<uint64_t,vector<int>,KH> ef;
    for(int i=0;i<mo;i++){
        int a=ofi[i],b=ofj[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=ofj[i];b=ofk[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
        a=ofk[i];b=ofi[i];if(a>b)swap(a,b);ef[((uint64_t)(uint32_t)a<<32)|b].push_back(i);
    }

    // Compute quadrics
    vector<QM> quadrics(no);
    for(int i=0;i<mo;i++){
        V3 p0{ovx[ofi[i]],ovy[ofi[i]],ovz[ofi[i]]},p1{ovx[ofj[i]],ovy[ofj[i]],ovz[ofj[i]]},p2{ovx[ofk[i]],ovy[ofk[i]],ovz[ofk[i]]};
        V3 n=cross(p1-p0,p2-p0);float area2=len2(n);if(area2<1e-30f)continue;
        float il=1.0f/sqrtf(area2),nx=n.x*il,ny=n.y*il,nz=n.z*il;
        float nd=-(nx*p0.x+ny*p0.y+nz*p0.z),w=sqrtf(area2)*0.5f;
        quadrics[ofi[i]].add(nx,ny,nz,nd,w);
        quadrics[ofj[i]].add(nx,ny,nz,nd,w);
        quadrics[ofk[i]].add(nx,ny,nz,nd,w);
    }

    // Union-Find for collapse tracking
    vector<int> parent(no);for(int i=0;i<no;i++)parent[i]=i;
    function<int(int)> find=[&](int x)->int{return parent[x]==x?x:parent[x]=find(parent[x]);};

    // Track which edges have been rejected (to avoid retrying)
    unordered_set<uint64_t,KH> rejected;

    // Edge heap: use precomputed edge costs, static priority
    struct EC{float cost;int a,b;V3 opt;};
    auto cmp=[](const EC&x,const EC&y){return x.cost>y.cost;};
    priority_queue<EC,vector<EC>,decltype(cmp)> heap(cmp);

    // Push all edges
    for(auto&kv:ef){
        int a=(int)(kv.first>>32),b=(int)(kv.first&0xFFFFFFFF);
        QM q;q.merge(quadrics[a]);q.merge(quadrics[b]);
        V3 opt=qemSolve(q);
        float cost=q.eval(opt);
        heap.push({cost,a,b,opt});
    }

    vector<char> alive(no,1);
    int current=no, target=max(50,no/15); // Target: ~6.7% of original (and beyond)
    int max_collapse=min(no*3,500000);
    int iters=0;

    while(current>target && !heap.empty() && iters<max_collapse){
        iters++;
        EC ec=heap.top();heap.pop();
        int ra=find(ec.a),rb=find(ec.b);
        if(!alive[ra]||!alive[rb]||ra==rb)continue;

        // Check if this edge was previously rejected
        uint64_t rej_key;{int mn=min(ra,rb),mx=max(ra,rb);rej_key=((uint64_t)(uint32_t)mn<<32)|mx;}
        if(rejected.count(rej_key))continue;

        // Simulate collapse: replace all a,b with ra in faces
        // Check if any edge in the affected 1-ring becomes NM
        unordered_map<uint64_t,int,KH> local_ef; // edge→face count in 1-ring

        // Collect all faces incident to ra or rb
        unordered_set<int> affected_faces;
        for(int fi:vf[ra])affected_faces.insert(fi);
        for(int fi:vf[rb])affected_faces.insert(fi);

        bool nm_found=false;
        for(int fi:affected_faces){
            int v[3]={ofi[fi],ofj[fi],ofk[fi]};
            // Replace rb with ra in this face
            int nv_[3];
            nv_[0]=(v[0]==rb)?ra:v[0];
            nv_[1]=(v[1]==rb)?ra:v[1];
            nv_[2]=(v[2]==rb)?ra:v[2];
            // Skip degenerate faces (two vertices become same)
            if(nv_[0]==nv_[1]||nv_[1]==nv_[2]||nv_[0]==nv_[2])continue;
            // Count edges in this face
            for(int k=0;k<3;k++){
                int ea=nv_[k],eb=nv_[(k+1)%3];
                if(ea==eb)continue;
                if(ea>eb)swap(ea,eb);
                uint64_t ek=((uint64_t)(uint32_t)ea<<32)|eb;
                local_ef[ek]++;
                if(local_ef[ek]>2){nm_found=true;break;}
            }
            if(nm_found)break;
        }

        if(nm_found){
            rejected.insert(rej_key);
            // Re-add with updated cost (slight bump to avoid immediate retry)
            continue;
        }

        // Accept collapse: merge rb→ra
        V3 opt=ec.opt;
        // Keep position within constraints: use midpoint if opt is far
        V3 pa{ovx[ra],ovy[ra],ovz[ra]},pb{ovx[rb],ovy[rb],ovz[rb]};
        float d2_ab=len2(pa-pb);
        float d2_opt_a=len2(opt-pa),d2_opt_b=len2(opt-pb);
        V3 use;
        if(d2_opt_a<=d2_ab&&d2_opt_b<=d2_ab)use=opt; // opt is within segment
        else if(quadrics[ra].eval(pa)<=quadrics[rb].eval(pb))use=pa;
        else use=pb;

        ovx[ra]=use.x;ovy[ra]=use.y;ovz[ra]=use.z;
        quadrics[ra].merge(quadrics[rb]);
        parent[rb]=ra;alive[rb]=0;current--;

        // Update faces in affected region
        for(int fi:affected_faces){
            if(ofi[fi]==rb)ofi[fi]=ra;
            if(ofj[fi]==rb)ofj[fi]=ra;
            if(ofk[fi]==rb)ofk[fi]=ra;
        }

        // Merge face lists
        for(int fi:vf[rb]){
            bool found=false;
            for(int f2:vf[ra])if(f2==fi){found=true;break;}
            if(!found)vf[ra].push_back(fi);
        }
        vf[rb].clear();

        // Push new edges: all neighbors of ra
        unordered_set<int> neighbors;
        for(int fi:vf[ra]){
            int v[3]={ofi[fi],ofj[fi],ofk[fi]};
            for(int k=0;k<3;k++){int rv=find(v[k]);if(rv!=ra&&alive[rv])neighbors.insert(rv);}
        }
        for(int nb:neighbors){
            int mn=min(ra,nb),mx=max(ra,nb);
            uint64_t nk=((uint64_t)(uint32_t)mn<<32)|mx;
            if(rejected.count(nk))continue;
            QM q;q.merge(quadrics[ra]);q.merge(quadrics[nb]);
            V3 o=qemSolve(q);
            float c=q.eval(o);
            heap.push({c,ra,nb,o});
        }

        if(iters%1000==0)fprintf(stderr,"  iter=%d current=%d target=%d\n",iters,current,target);
    }

    fprintf(stderr,"v84: input %d/%d -> QEM -> %d/%d (iters=%d)\n",nv,nf,current,(int)ofi.size(),iters);

    // Compact vertices
    vector<int> remap(no,-1);
    vector<float> nvx,nvy,nvz;
    for(int i=0;i<no;i++){
        int r=find(i);
        if(alive[r]&&r==i){remap[i]=(int)nvx.size();nvx.push_back(ovx[i]);nvy.push_back(ovy[i]);nvz.push_back(ovz[i]);}
    }
    for(int i=0;i<no;i++){int r=find(i);if(!alive[r]||r!=i)remap[i]=remap[find(i)];}

    // Remap faces, filter degenerates
    vector<int> nfi,nfj,nfk;
    for(int i=0;i<(int)ofi.size();i++){
        int a=remap[ofi[i]],b=remap[ofj[i]],c=remap[ofk[i]];
        if(a<0||b<0||c<0||a==b||b==c||a==c)continue;
        V3 p0{nvx[a],nvy[a],nvz[a]},p1{nvx[b],nvy[b],nvz[b]},p2{nvx[c],nvy[c],nvz[c]};
        if(len2(cross(p1-p0,p2-p0))<1e-25f)continue;
        nfi.push_back(a);nfj.push_back(b);nfk.push_back(c);
    }
    ovx.swap(nvx);ovy.swap(nvy);ovz.swap(nvz);
    ofi.swap(nfi);ofj.swap(nfj);ofk.swap(nfk);

    // Cleanup + normals
    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);
    bfsNormals(ovx,ovy,ovz,ofi,ofj,ofk);
    cleanup(ovx,ovy,ovz,ofi,ofj,ofk);

    if(ofi.size()<4){printf("4 4\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n");return 0;}

    string out;out.reserve(ovx.size()*40+ofi.size()*24+32);char l[96];
    int nn=snprintf(l,sizeof l,"%d %d\n",(int)ovx.size(),(int)ofi.size());out.append(l,nn);
    for(int i=0;i<(int)ovx.size();i++){nn=snprintf(l,sizeof l,"v %.10g %.10g %.10g\n",ovx[i],ovy[i],ovz[i]);out.append(l,nn);}
    for(int i=0;i<(int)ofi.size();i++){nn=snprintf(l,sizeof l,"f %d %d %d\n",ofi[i]+1,ofj[i]+1,ofk[i]+1);out.append(l,nn);}
    fwrite(out.data(),1,out.size(),stdout);
    return 0;
}
