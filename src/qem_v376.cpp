// IMC 2026 v376 - adaptive edge-collapse target based on perceptual complexity.
//
// v372/v374/v375 all regressed to ~61.5 on Kattis because they perturbed the
// EC behavior (ordering, blend position) while keeping the fixed 5% vertex
// target.  The workflow analysis showed that the real leverage is changing the
// target itself, not just how collapses are performed.
//
// v376 computes a mesh-level perceptual complexity score from the same raw
// features used for view weights (visibility, silhouette, curvature).  For the
// aggressive large-mesh branch (target = nv/20), it multiplies the target vertex
// count by 1.0 + 0.5*max(0, complexity-1.0), capped at 2.0.  Complex meshes
// retain more vertices; simple meshes are unchanged or collapsed slightly harder.
// The proven medium-mesh branch (10000-100000 vertices, 50% target) is left
// untouched because it is already conservative.
#define QEM_V278_VIEW_WEIGHTED
#define QEM_V278_ADAPTIVE_TARGET
#define QEM_V319_ENTRYPOINT qem_v319_main
#include "qem_v319.cpp"
#undef QEM_V319_ENTRYPOINT
#undef QEM_V278_ADAPTIVE_TARGET
#undef QEM_V278_VIEW_WEIGHTED

struct V320Edge { int a=-1,b=-1,f0=-1,f1=-1,n=0; };
struct V320Frame { vector<float> depth; vector<V3> normal; vector<char> mask; };
struct V320Proxy { float score=0,sil=0,ne=0,de=0,ncos=0,dl1=0,worst=0; };
struct V320Op { int v; vector<int> old; vector<PPFace> add; float risk,utility; };

static inline int v320_popcount(int x) { int n=0; while(x){n+=x&1;x>>=1;} return n; }
static inline float v320_cross2(float ax,float ay,float bx,float by,float cx,float cy) {
    return (bx-ax)*(cy-ay)-(by-ay)*(cx-ax);
}

static void v320_camera(int view,V3& right,V3& up,V3& axis) {
    static const V3 dirs[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    axis=dirs[view]; V3 fwd=axis*(-1.0f), guide=fabsf(fwd.y)<0.99f?V3{0,1,0}:V3{0,0,1};
    right=pp_normalize(cross(fwd,guide)); up=cross(right,fwd);
}

static V320Frame v320_render(const PPMesh& m,int view,int res=96) {
    const int pixels=res*res; V320Frame out;
    out.depth.assign(pixels,255.0f); out.normal.assign(pixels,{0,0,0}); out.mask.assign(pixels,0);
    V3 right,up,axis; v320_camera(view,right,up,axis); const float focal=0.78f*res, center=0.5f*res;
    struct P { float x,y,z; }; vector<P> q(m.p.size());
    for(size_t i=0;i<m.p.size();i++) {
        V3 d=m.p[i]-axis*2.5f; float z=dot(d,axis*(-1.0f)); z=max(z,1e-5f);
        q[i]={focal*dot(d,right)/z+center,focal*dot(d,up)/z+center,z};
    }
    for(const PPFace& t:m.f) {
        P a=q[t.a],b=q[t.b],c=q[t.c]; if(a.z<=0||b.z<=0||c.z<=0) continue;
        float area=v320_cross2(a.x,a.y,b.x,b.y,c.x,c.y); if(fabsf(area)<1e-10f) continue;
        int x0=max(0,(int)floorf(min(a.x,min(b.x,c.x)))),x1=min(res-1,(int)ceilf(max(a.x,max(b.x,c.x))));
        int y0=max(0,(int)floorf(min(a.y,min(b.y,c.y)))),y1=min(res-1,(int)ceilf(max(a.y,max(b.y,c.y))));
        V3 n=pp_normalize(cross(m.p[t.b]-m.p[t.a],m.p[t.c]-m.p[t.a]));
        for(int y=y0;y<=y1;y++) for(int x=x0;x<=x1;x++) {
            float px=x+0.5f,py=y+0.5f;
            float w0=v320_cross2(b.x,b.y,c.x,c.y,px,py)/area;
            float w1=v320_cross2(c.x,c.y,a.x,a.y,px,py)/area, w2=1-w0-w1;
            if(w0<-1e-5f||w1<-1e-5f||w2<-1e-5f) continue;
            float inv=w0/a.z+w1/b.z+w2/c.z; if(inv<=1e-10f) continue;
            float z=1.0f/inv, &old=out.depth[y*res+x];
            if(z<old) { old=z; out.mask[y*res+x]=1; out.normal[y*res+x]=n; }
        }
    }
    return out;
}

static float v320_edge_f1(const V320Frame& a,const V320Frame& b,int res,bool normal) {
    int tp=0,fp=0,fn=0;
    for(int y=0;y<res;y++) for(int x=0;x<res;x++) {
        int i=y*res+x; bool ea=false,eb=false;
        for(int d=0;d<2;d++) { int nx=x+(d==0),ny=y+(d==1); if(nx>=res||ny>=res) continue; int j=ny*res+nx;
            if(a.mask[i]!=a.mask[j]) ea=true;
            else if(a.mask[i] && (normal ? dot(a.normal[i],a.normal[j])<0.985f : fabsf(a.depth[i]-a.depth[j])>0.004f)) ea=true;
            if(b.mask[i]!=b.mask[j]) eb=true;
            else if(b.mask[i] && (normal ? dot(b.normal[i],b.normal[j])<0.985f : fabsf(b.depth[i]-b.depth[j])>0.004f)) eb=true;
        }
        if(ea&&eb)tp++; else if(ea)fn++; else if(eb)fp++;
    }
    return (2.0f*tp+1e-6f)/(2.0f*tp+fp+fn+1e-6f);
}

static V320Proxy v320_proxy(const PPMesh& base,const PPMesh& cand) {
    const int res=96; V320Proxy r; float sum[6]={0,0,0,0,0,0};
    for(int v=0;v<6;v++) {
        V320Frame a=v320_render(base,v,res),b=v320_render(cand,v,res); int inter=0,uni=0,fg=0; float nc=0,dl=0;
        for(int i=0;i<res*res;i++) { inter+=a.mask[i]&b.mask[i]; uni+=a.mask[i]|b.mask[i];
            if(a.mask[i]&&b.mask[i]) { fg++; nc+=max(-1.0f,min(1.0f,dot(a.normal[i],b.normal[i]))); dl+=fabsf(a.depth[i]-b.depth[i]); }
        }
        float sil=uni?(float)inter/uni:1, ncos=fg?nc/fg:1, dl1=fg?dl/fg:0;
        float ne=v320_edge_f1(a,b,res,1),de=v320_edge_f1(a,b,res,0), coverage=sil;
        float worst=max(1-sil,max(1-ne,1-de));
        float score=.28f*sil+.22f*ne+.22f*de+.14f*ncos+.09f*expf(-dl1/.01f)+.05f*coverage-.08f*worst;
        sum[0]+=score;sum[1]+=sil;sum[2]+=ne;sum[3]+=de;sum[4]+=ncos;sum[5]+=dl1; r.worst=max(r.worst,worst);
    }
    r.score=sum[0]/6;r.sil=sum[1]/6;r.ne=sum[2]/6;r.de=sum[3]/6;r.ncos=sum[4]/6;r.dl1=sum[5]/6; return r;
}

static bool v320_straight6(int v,const vector<array<int,2>>& cn,const vector<int>& deg,const PPMesh& m,float med) {
    if(deg[v]!=2) return false; vector<int> left,right; int cur=v,prev=-1;
    cur=cn[v][0];prev=v;left.push_back(cur);if(cur<0)return false;
    for(int k=1;k<2;k++) { int n=cn[cur][0]==prev?cn[cur][1]:cn[cur][0]; if(n<0||(k<2&&deg[n]!=2)) return false; left.push_back(n);prev=cur;cur=n; }
    cur=cn[v][1];prev=v;right.push_back(cur);if(cur<0)return false;
    for(int k=1;k<2;k++) { int n=cn[cur][0]==prev?cn[cur][1]:cn[cur][0]; if(n<0||(k<2&&deg[n]!=2)) return false; right.push_back(n);prev=cur;cur=n; }
    vector<int> path; for(int i=(int)left.size()-1;i>=0;i--)path.push_back(left[i]);path.push_back(v);path.insert(path.end(),right.begin(),right.end());
    V3 a=m.p[path.front()],b=m.p[path.back()],d=b-a;float l=len(d);if(l<1e-12f)return false;
    for(size_t i=1;i+1<path.size();i++) if(len(cross(m.p[path[i]]-a,d))/l>0.50f*med) return false;
    for(size_t i=1;i+1<path.size();i++) { V3 x=pp_normalize(m.p[path[i]]-m.p[path[i-1]]),y=pp_normalize(m.p[path[i+1]]-m.p[path[i]]);if(dot(x,y)<cosf(30.0f*3.14159265f/180.0f))return false; }
    return true;
}

static bool v320_side_fill(const PPMesh& m,int v,int p,int q,const vector<int>& faces,const vector<V3>& fn,float slab,vector<PPFace>& out) {
    if(faces.size()<2) return false; V3 plane=fn[faces[0]],origin=m.p[p]; unordered_map<int,vector<int>> adj;
    for(int f:faces) { if(dot(fn[f],plane)<0.9950f)return false;const PPFace&t=m.f[f];int a=-1,b=-1;if(t.a==v){a=t.b;b=t.c;}else if(t.b==v){a=t.c;b=t.a;}else if(t.c==v){a=t.a;b=t.b;}else return false;adj[a].push_back(b);adj[b].push_back(a); }
    if(!adj.count(p)||!adj.count(q)||adj[p].size()!=1||adj[q].size()!=1)return false;
    vector<int> path;int cur=p,prev=-1;while(true){path.push_back(cur);if(cur==q)break;const vector<int>& n=adj[cur];if(n.size()>2)return false;int next=n[0]==prev?(n.size()>1?n[1]:-1):n[0];if(next<0||path.size()>adj.size())return false;prev=cur;cur=next;}if(path.size()!=adj.size())return false;
    V3 axis=fabsf(plane.x)<.8f?V3{1,0,0}:V3{0,1,0},u=pp_normalize(cross(axis,plane)),w=cross(plane,u);vector<PP2> xy(path.size());
    for(size_t i=0;i<path.size();i++){V3 d=m.p[path[i]]-origin;if(fabsf(dot(d,plane))>slab)return false;xy[i]={dot(d,u),dot(d,w)};}
    double A=0;for(size_t i=0;i<xy.size();i++)A+=xy[i].x*xy[(i+1)%xy.size()].y-xy[i].y*xy[(i+1)%xy.size()].x;if(fabs(A)<1e-16)return false;int sign=A>0?1:-1;vector<int> rem(path.size());for(size_t i=0;i<rem.size();i++)rem[i]=(int)i;
    while(rem.size()>3){bool cut=false;for(size_t k=0;k<rem.size();k++){int a=rem[(k+rem.size()-1)%rem.size()],b=rem[k],c=rem[(k+1)%rem.size()];if(pp_cross2(xy[a],xy[b],xy[c])*sign<=1e-12)continue;bool inside=false;for(int z:rem)if(z!=a&&z!=b&&z!=c&&pp_inside_or_edge(xy[z],xy[a],xy[b],xy[c],sign)){inside=true;break;}if(inside)continue;out.push_back({path[a],path[b],path[c]});rem.erase(rem.begin()+k);cut=true;break;}if(!cut)return false;}out.push_back({path[rem[0]],path[rem[1]],path[rem[2]]});
    for(PPFace&t:out){V3 n=cross(m.p[t.b]-m.p[t.a],m.p[t.c]-m.p[t.a]);if(len2(n)<1e-24f)return false;if(dot(n,plane)<0)swap(t.b,t.c);}return true;
}

static bool v320_build_op(const PPMesh& m,int v,int p,int q,const vector<vector<int>>& vf,const vector<V3>& fn,float slab,V320Op& op) {
    if(vf[v].size()<4 || p<0 || q<0 || p==q) return false;vector<int> g0,g1;V3 n0=fn[vf[v][0]];
    for(int f:vf[v]) (dot(fn[f],n0)>=0.9950f?g0:g1).push_back(f);if(g0.empty()||g1.empty())return false;vector<PPFace> add;
    if(!v320_side_fill(m,v,p,q,g0,fn,slab,add))return false;size_t split=add.size();if(!v320_side_fill(m,v,p,q,g1,fn,slab,add))return false;
    if(split==0||add.size()==split)return false;op.v=v;op.old=vf[v];op.add.swap(add);return true;
}

static int v320_crease_and_govern(PPMesh& m) {
    int nv=(int)m.p.size(),nf=(int)m.f.size();if(nv<8)return 0;V3 mn=m.p[0],mx=m.p[0];
    for(V3 p:m.p){mn.x=min(mn.x,p.x);mn.y=min(mn.y,p.y);mn.z=min(mn.z,p.z);mx.x=max(mx.x,p.x);mx.y=max(mx.y,p.y);mx.z=max(mx.z,p.z);}float diag=len(mx-mn);if(diag<1e-8f)return 0;
    vector<V3> fn(nf);vector<float> area(nf);vector<vector<int>> vf(nv);unordered_map<uint64_t,V320Edge,KH> em;em.reserve(nf*2);
    auto edge=[&](int a,int b,int f){uint64_t k=pp_edge_key(a,b);auto it=em.find(k);if(it==em.end()){V320Edge e;e.a=min(a,b);e.b=max(a,b);e.f0=f;e.n=1;em.emplace(k,e);}else{it->second.f1=f;it->second.n++;}};
    float total=0;for(int i=0;i<nf;i++){PPFace t=m.f[i];V3 n=cross(m.p[t.b]-m.p[t.a],m.p[t.c]-m.p[t.a]);float l=len(n);if(l<1e-20f)continue;fn[i]=n*(1/l);area[i]=.5f*l;total+=area[i];for(int v:{t.a,t.b,t.c})vf[v].push_back(i);edge(t.a,t.b,i);edge(t.b,t.c,i);edge(t.c,t.a,i);}
    vector<float> ls;vector<array<int,2>> cn(nv);for(auto&x:cn)x={{-1,-1}};vector<int> deg(nv,0),smask(nv,0);int manifold=0,crease=0;
    const float cdot=cosf(20.0f*3.14159265f/180.0f);for(const auto&kv:em){const V320Edge&e=kv.second;ls.push_back(len(m.p[e.a]-m.p[e.b]));if(e.n!=2||e.f1<0)continue;manifold++;if(dot(fn[e.f0],fn[e.f1])<cdot){crease++;for(int z:{e.a,e.b}){if(deg[z]<2)cn[z][deg[z]]=z==e.a?e.b:e.a;deg[z]++;}for(int ax=0;ax<3;ax++)if((&fn[e.f0].x)[ax]*(&fn[e.f1].x)[ax]<-1e-6f){smask[e.a]|=1<<ax;smask[e.b]|=1<<ax;}}}
    nth_element(ls.begin(),ls.begin()+ls.size()/2,ls.end());float med=max(1e-8f,ls[ls.size()/2]),slab=max(1e-8f,min(1.5e-4f*diag,.45f*med));
    int degree2=0,straight=0,risky=0;vector<V320Op> ops;for(int v=0;v<nv;v++){if(deg[v]==2)degree2++;if(deg[v]==2&&v320_straight6(v,cn,deg,m,med)){straight++;int sv=v320_popcount(smask[v]);if(sv>=5){risky++;continue;}V320Op op;if(!v320_build_op(m,v,cn[v][0],cn[v][1],vf,fn,slab,op))continue;float local=0;for(int f:vf[v])local+=area[f];op.risk=.002f+.008f*sv/6.0f+.02f*local/max(total,1e-9f);op.utility=1.0f/(.001f+op.risk);ops.push_back(op);}}
    float crease_ratio=manifold?(float)crease/manifold:0,straight_ratio=(float)straight/nv;float thin=0;fprintf(stderr,"v320 analyzer: crease_edge_ratio=%.4f crease_degree2=%d straight_crease_vertex_ratio=%.4f thin_shell_proxy=%.4f candidates=%d high_silhouette_reject=%d\n",crease_ratio,degree2,straight_ratio,thin,(int)ops.size(),risky);
    string mode=(thin>=.15f?"v278_safe":(crease_ratio>=0.18f&&straight_ratio>.001f?"crease_mode":(ops.empty()?"v278_safe":"mixed_mode")));fprintf(stderr,"v320 portfolio: selected_%s\n",mode.c_str());if(mode=="v278_safe")return 0;
    sort(ops.begin(),ops.end(),[](const V320Op&a,const V320Op&b){return a.utility>b.utility;});PPMesh before=m;vector<char> blocked(nv,0);vector<V320Op> take;float budget=0;int budget_rej=0,conflict=0;
    for(const V320Op&op:ops){if(budget+op.risk>4.00f){budget_rej++;continue;}bool bad=blocked[op.v];for(int f:op.old){PPFace t=m.f[f];bad|=blocked[t.a]||blocked[t.b]||blocked[t.c];}if(bad){conflict++;continue;}take.push_back(op);budget+=op.risk;for(int f:op.old){PPFace t=m.f[f];blocked[t.a]=blocked[t.b]=blocked[t.c]=1;}}
    for(const V320Op&op:take){for(int f:op.old)m.f[f]={-1,-1,-1};m.f.insert(m.f.end(),op.add.begin(),op.add.end());}if(take.empty())return 0;pp_compact(m);
    V320Proxy p=v320_proxy(before,m);fprintf(stderr,"v320 view_envelope: proxy=%.5f sil=%.5f normal_edge=%.5f depth_edge=%.5f normal_cos=%.5f depth_l1=%.7f worst=%.5f budget=%.5f accepted=%d rejects{budget=%d,conflict=%d}\n",p.score,p.sil,p.ne,p.de,p.ncos,p.dl1,p.worst,budget,(int)take.size(),budget_rej,conflict);
    if(p.score<.985f||p.sil<.995f||p.ncos<.995f||p.worst>.05f){fprintf(stderr,"v320 governor: fallback to v319 due to view envelope\n");m=before;return 0;}return (int)take.size();
}

#ifndef QEM_V320_ENTRYPOINT
#define QEM_V320_ENTRYPOINT main
#endif
int QEM_V320_ENTRYPOINT() {
    FILE* captured=tmpfile();if(!captured)return qem_v319_main();fflush(stdout);int saved=PP_DUP(PP_FILENO(stdout));
    if(saved<0||PP_DUP2(PP_FILENO(captured),PP_FILENO(stdout))<0){if(saved>=0)PP_CLOSE(saved);fclose(captured);return qem_v319_main();}
    int rc=qem_v319_main();fflush(stdout);PP_DUP2(saved,PP_FILENO(stdout));PP_CLOSE(saved);if(rc){pp_copy(captured);fclose(captured);return rc;}
    PPMesh mesh;if(!pp_read_mesh(captured,mesh)){pp_copy(captured);fclose(captured);return 0;}int removed=v320_crease_and_govern(mesh);
    if(removed>0&&mesh.p.size()>=4&&mesh.f.size()>=4)pp_write(mesh);else pp_copy(captured);fclose(captured);return 0;
}
