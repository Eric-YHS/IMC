//IMC 2026 qem_v400
#define _CRT_SECURE_NO_WARNINGS
#define _GNU_SOURCE
#ifndef _WIN32
#include <unistd.h>
#endif
#define QEM_V320_ENTRYPOINT qem_v391_baseline_main
#include "qem_v391.cpp"
#undef QEM_V320_ENTRYPOINT

#include <chrono>
#include <unordered_set>
#include <functional>
#include <numeric>

using M=unordered_map<uint64_t,PPEdge,KH>;
using VI=vector<int>;
using VVI=vector<VI>;
using VF=vector<float>;
using VV=vector<V3>;
using VC=vector<char>;
using VP=vector<PPFace>;

static std::chrono::steady_clock::time_point prep_deadline;
static bool prep_ok(){ return std::chrono::steady_clock::now() < prep_deadline; }
static void prep_set_deadline(int ms){
  prep_deadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(ms);
}

static bool slurp(VC&out){
  out.clear();char tmp[1<<16];size_t n;
  while((n=fread(tmp,1,sizeof(tmp),stdin))>0)out.insert(out.end(),tmp,tmp+n);
  return !out.empty();
}
static bool parse(const VC&buf,PPMesh&m){
  FILE*f=tmpfile();if(!f)return false;
  fwrite(buf.data(),1,buf.size(),f);fflush(f);rewind(f);
  bool ok=pp_read_mesh(f,m);fclose(f);return ok;
}
static bool baseline(const VC&input,PPMesh&out){
  FILE*in=tmpfile();if(!in)return false;
  fwrite(input.data(),1,input.size(),in);fflush(in);rewind(in);
  FILE*cap=tmpfile();if(!cap){fclose(in);return false;}
  int si=PP_DUP(PP_FILENO(stdin)),so=PP_DUP(PP_FILENO(stdout));
  bool ok=(si>=0&&so>=0);
  if(ok)ok=(PP_DUP2(PP_FILENO(in),PP_FILENO(stdin))>=0);
  if(ok)ok=(PP_DUP2(PP_FILENO(cap),PP_FILENO(stdout))>=0);
  int rc=-1;if(ok){rc=qem_v391_baseline_main();fflush(stdout);}
  if(si>=0){PP_DUP2(si,PP_FILENO(stdin));PP_CLOSE(si);}
  if(so>=0){PP_DUP2(so,PP_FILENO(stdout));PP_CLOSE(so);}
  fclose(in);if(rc!=0||!ok){fclose(cap);return false;}
  rewind(cap);bool r=pp_read_mesh(cap,out);fclose(cap);return r;
}

struct Adj{VV fn;VF fa;VVI fadj;M edges;float diag=0;};

static void badj(const PPMesh&m,Adj&A){
  int nf=(int)m.f.size();
  A.fn.resize(nf);A.fa.resize(nf);A.fadj.assign(nf,{});A.edges.clear();
  for(int i=0;i<nf;i++){
    const PPFace&t=m.f[i];
    V3 a=m.p[t.a],b=m.p[t.b],c=m.p[t.c];
    V3 raw=cross(b-a,c-a);float l=len(raw);
    if(l>1e-20f)A.fn[i]=raw*(1.0f/l);A.fa[i]=0.5f*l;
  }
  auto add=[&](int a,int b,int fid){
    uint64_t k=pp_edge_key(a,b);auto it=A.edges.find(k);
    if(it==A.edges.end()){PPEdge e;e.a=min(a,b);e.b=max(a,b);e.face[e.n++]=fid;A.edges.emplace(k,e);}
    else if(it->second.n<3)it->second.face[it->second.n++]=fid;
    else it->second.n++;
  };
  for(int i=0;i<nf;i++){const PPFace&t=m.f[i];add(t.a,t.b,i);add(t.b,t.c,i);add(t.c,t.a,i);}
  for(const auto&kv:A.edges){
    const PPEdge&e=kv.second;
    if(e.n!=2)continue;
    int f0=e.face[0],f1=e.face[1];
    if(f0<0||f1<0||A.fa[f0]<=0||A.fa[f1]<=0)continue;
    A.fadj[f0].push_back(f1);A.fadj[f1].push_back(f0);
  }
  V3 mn=m.p[0],mx=m.p[0];
  for(const V3&v:m.p){
    mn.x=min(mn.x,v.x);mx.x=max(mx.x,v.x);mn.y=min(mn.y,v.y);mx.y=max(mx.y,v.y);mn.z=min(mn.z,v.z);mx.z=max(mx.z,v.z);
  }
  A.diag=len(mx-mn);
}

struct Pat{VI faces;V3 n{0,0,0};V3 origin;V3 mn{0,0,0};V3 mx{0,0,0};};

static void grow(const PPMesh&m,const Adj&A,float dot_gate,float plane_tol,VI&pid,vector<Pat>&patches,int min_faces){
  int nf=(int)m.f.size();pid.assign(nf,-1);patches.clear();
  for(int seed=0;seed<nf;seed++){
    if(A.fa[seed]<=0||pid[seed]>=0)continue;
    int id=(int)patches.size();patches.emplace_back();
    Pat&p=patches.back();
    V3 sum_n=A.fn[seed]*A.fa[seed],sum_c=m.p[m.f[seed].a]*A.fa[seed];float sum_a=A.fa[seed];
    p.n=A.fn[seed];p.origin=m.p[m.f[seed].a];
    p.mn=p.mx=m.p[m.f[seed].a];
    VI todo(1,seed);pid[seed]=id;
    while(!todo.empty()){
      int f=todo.back();todo.pop_back();p.faces.push_back(f);
      for(int g:A.fadj[f])if(pid[g]<0&&A.fa[g]>0){
        V3 cur_n=pp_normalize(sum_n),cur_o=sum_c*(1.0f/max(sum_a,1e-12f));
        const PPFace&t=m.f[g];
        float r=max(fabsf(dot(m.p[t.a]-cur_o,cur_n)),max(fabsf(dot(m.p[t.b]-cur_o,cur_n)),fabsf(dot(m.p[t.c]-cur_o,cur_n))));
        if(dot(A.fn[g],cur_n)<dot_gate||r>plane_tol)continue;
        pid[g]=id;todo.push_back(g);sum_n=sum_n+A.fn[g]*A.fa[g];sum_c=sum_c+m.p[m.f[g].a]*A.fa[g];sum_a+=A.fa[g];
        for(int v:{t.a,t.b,t.c}){
          p.mn.x=min(p.mn.x,m.p[v].x);p.mn.y=min(p.mn.y,m.p[v].y);p.mn.z=min(p.mn.z,m.p[v].z);
          p.mx.x=max(p.mx.x,m.p[v].x);p.mx.y=max(p.mx.y,m.p[v].y);p.mx.z=max(p.mx.z,m.p[v].z);
        }
      }
    }
    p.n=pp_normalize(sum_n);p.origin=sum_c*(1.0f/max(sum_a,1e-12f));
    if((int)p.faces.size()<min_faces){for(int f:p.faces)pid[f]=-1;p.faces.clear();}
  }
}

static bool bloops(const PPMesh&m,const Adj&A,const Pat&p,const VI&pid,VVI&loops){
  loops.clear();
  vector<uint64_t> bedge;
  for(int f:p.faces){
    const PPFace&t=m.f[f];int v[3]={t.a,t.b,t.c};
    for(int k=0;k<3;k++){
      uint64_t kc=pp_edge_key(v[k],v[(k+1)%3]);
      auto it=A.edges.find(kc);if(it==A.edges.end())continue;
      const PPEdge&e=it->second;
      bool b=(e.n!=2);
      if(!b){int o=(e.face[0]==f)?e.face[1]:e.face[0];b=(o<0||pid[o]!=pid[f]);}
      if(b)bedge.push_back(kc);
    }
  }
  int nv=(int)m.p.size();
  VVI adj(nv);
  for(uint64_t k:bedge){int a=(int)(k>>32),b=(int)k;adj[a].push_back(b);adj[b].push_back(a);}
  for(int f:p.faces){
    const PPFace&t=m.f[f];
    for(int v:{t.a,t.b,t.c})if((int)adj[v].size()==2){if(adj[v][0]==adj[v][1])return false;}
  }
  for(int i=0;i<nv;i++)if((int)adj[i].size()!=0&&(int)adj[i].size()!=2)return false;
  VC seen(nv,0);
  for(int s=0;s<nv;s++)if(!seen[s]&&!adj[s].empty()){
    if((int)adj[s].size()!=2)return false;
    VI loop;int cur=s,prev=-1;
    while(true){
      loop.push_back(cur);seen[cur]=1;
      const VI&nb=adj[cur];int next=(nb[0]==prev)?nb[1]:nb[0];
      if(next==s)break;
      if(seen[next]||next<0)return false;
      prev=cur;cur=next;
      if((int)loop.size()>nv+1)return false;
    }
    if(loop.size()>=3)loops.push_back(move(loop));
  }
  return true;
}

static bool ear(const PPMesh&m,const VI&loop,const V3&pn,const V3&po,float plane_tol,VP&out){
  if(loop.size()<3)return false;
  V3 axis=fabsf(pn.x)<0.8f?V3{1,0,0}:V3{0,1,0};
  V3 u=pp_normalize(cross(axis,pn)),w=cross(pn,u);
  vector<PP2> q(loop.size());
  for(size_t i=0;i<loop.size();i++){
    V3 d=m.p[loop[i]]-po;if(fabsf(dot(d,pn))>plane_tol)return false;
    q[i]={dot(d,u),dot(d,w)};
  }
  double A=0;for(size_t i=0;i<q.size();i++)A+=q[i].x*q[(i+1)%q.size()].y-q[i].y*q[(i+1)%q.size()].x;
  if(fabs(A)<1e-16)return false;
  int orient=A>0?1:-1;
  VI rem(loop.size());for(size_t i=0;i<rem.size();i++)rem[i]=(int)i;
  VP tmp;tmp.reserve(loop.size()-2);
  while(rem.size()>3){
    if(!prep_ok())return false;
    bool cut=false;
    for(size_t k=0;k<rem.size();k++){
      int ia=rem[(k+rem.size()-1)%rem.size()],ib=rem[k],ic=rem[(k+1)%rem.size()];
      if(pp_cross2(q[ia],q[ib],q[ic])*orient<=1e-12)continue;
      bool in=false;
      for(int id:rem)if(id!=ia&&id!=ib&&id!=ic&&pp_inside_or_edge(q[id],q[ia],q[ib],q[ic],orient)){in=true;break;}
      if(in)continue;
      tmp.push_back({loop[ia],loop[ib],loop[ic]});rem.erase(rem.begin()+k);cut=true;break;
    }
    if(!cut)return false;
  }
  tmp.push_back({loop[rem[0]],loop[rem[1]],loop[rem[2]]});
  for(PPFace&t:tmp){
    V3 n=cross(m.p[t.b]-m.p[t.a],m.p[t.c]-m.p[t.a]);
    if(len2(n)<1e-24f)return false;
    if(dot(n,pn)<0)swap(t.b,t.c);
  }
  out.insert(out.end(),tmp.begin(),tmp.end());return true;
}

static double rdp_dist2(const PP2&p,const PP2&a,const PP2&b){
  double dx=b.x-a.x,dy=b.y-a.y,d2=dx*dx+dy*dy;
  if(d2<1e-24)return (p.x-a.x)*(p.x-a.x)+(p.y-a.y)*(p.y-a.y);
  double t=max(0.0,min(1.0,((p.x-a.x)*dx+(p.y-a.y)*dy)/d2));
  double px=a.x+t*dx,py=a.y+t*dy;
  return (p.x-px)*(p.x-px)+(p.y-py)*(p.y-py);
}

static bool rdp_loop(const PPMesh&m,const VI&loop,const V3&pn,const V3&po,float eps,VI&out){
  int n=(int)loop.size();if(n<3)return false;
  V3 axis=fabsf(pn.x)<0.8f?V3{1,0,0}:V3{0,1,0};
  V3 u=pp_normalize(cross(axis,pn)),w=cross(pn,u);
  vector<PP2> q(n);
  for(int i=0;i<n;i++){V3 d=m.p[loop[i]]-po;q[i]={dot(d,u),dot(d,w)};}
  if(!prep_ok())return false;
  double best=-1;int si=0,sj=0;
  for(int i=0;i<n;i++){
    if(!prep_ok())return false;
    for(int j=i+1;j<n;j++){
      double dx=q[i].x-q[j].x,dy=q[i].y-q[j].y,d2=dx*dx+dy*dy;
      if(d2>best){best=d2;si=i;sj=j;}
    }
  }
  double eps2=(double)eps*eps;
  auto chain=[&](int a,int b)->VI{
    if(a==b)return {};
    int len=(b>=a)?(b-a+1):(n-a+b+1);
    VC keep(len,0);keep[0]=keep[len-1]=1;
    function<void(int,int)> go=[&](int ca,int cb){
      if(!prep_ok()||cb<=ca+1)return;
      double md=-1;int far=-1;
      for(int k=ca+1;k<cb;k++){
        int ia=(a+ca)%n,ib=(a+cb)%n,ik=(a+k)%n;
        double d=rdp_dist2(q[ik],q[ia],q[ib]);if(d>md){md=d;far=k;}
      }
      if(md<=eps2)return;
      keep[far]=1;go(ca,far);go(far,cb);
    };
    go(0,len-1);
    VI res;
    for(int k=0;k<len;k++)if(keep[k])res.push_back(loop[(a+k)%n]);
    return res;
  };
  VI p1=chain(si,sj),p2=chain(sj,si);
  if(p1.empty()||p2.empty())return false;
  out=p1;
  for(size_t i=1;i+1<p2.size();i++)out.push_back(p2[i]);
  return out.size()>=3;
}

static bool seg_intersect_proper(const PP2&a,const PP2&b,const PP2&c,const PP2&d){
  double c1=pp_cross2(a,b,c),c2=pp_cross2(a,b,d);
  double d1=pp_cross2(c,d,a),d2=pp_cross2(c,d,b);
  if(fabs(c1)<1e-12 && fabs(c2)<1e-12){
    if(fabs(b.x-a.x)>fabs(b.y-a.y)){
      double lo=min(a.x,b.x),hi=max(a.x,b.x),clo=min(c.x,d.x),chi=max(c.x,d.x);
      return !(hi<clo || lo>chi);
    }else{
      double lo=min(a.y,b.y),hi=max(a.y,b.y),clo=min(c.y,d.y),chi=max(c.y,d.y);
      return !(hi<clo || lo>chi);
    }
  }
  return c1*c2<=1e-12 && d1*d2<=1e-12;
}

static bool loop_self_intersect(const vector<PP2>&q){
  int n=(int)q.size();if(n<4)return false;
  for(int i=0;i<n;i++){
    if(!prep_ok())return true; // abort as unsafe
    int i2=(i+1)%n;
    for(int j=i+2;j<n;j++){
      int j2=(j+1)%n;
      if(i==j||i2==j||j2==i||(i==0&&j2==0))continue;
      if(seg_intersect_proper(q[i],q[i2],q[j],q[j2]))return true;
    }
  }
  return false;
}

static bool mesh_valid(const PPMesh&m){
  if(m.p.size()<3||m.f.size()<1)return false;
  int nv=(int)m.p.size();
  unordered_map<uint64_t,int,KH> ec;ec.reserve(m.f.size()*3);
  for(const PPFace&t:m.f){
    if(t.a<0||t.b<0||t.c<0||t.a>=nv||t.b>=nv||t.c>=nv)return false;
    if(t.a==t.b||t.b==t.c||t.c==t.a)return false;
    V3 n=cross(m.p[t.b]-m.p[t.a],m.p[t.c]-m.p[t.a]);if(len2(n)<1e-24f)return false;
    uint64_t k1=pp_edge_key(t.a,t.b),k2=pp_edge_key(t.b,t.c),k3=pp_edge_key(t.c,t.a);
    ++ec[k1];++ec[k2];++ec[k3];
  }
  for(const auto&kv:ec)if(kv.second!=2)return false;
  return true;
}

static bool prep2(const PPMesh&in,PPMesh&out,float eps_ratio,int min_faces){
  prep_set_deadline(2500);
  Adj A;badj(in,A);
  if(A.diag<1e-12f||!prep_ok())return false;
  float plane_tol=max(1e-8f,5e-5f*A.diag);
  float eps=max(1e-8f,eps_ratio*A.diag);
  VI pid;vector<Pat>patches;
  grow(in,A,0.9992f,plane_tol,pid,patches,min_faces);
  if(patches.empty())return false;
  VC alive(in.f.size(),1);VP add;
  int accept=0;
  for(const Pat&p:patches){
    if(!prep_ok())break;
    VVI loops;
    if(!bloops(in,A,p,pid,loops))continue;
    if(loops.size()!=1)continue;
    const VI&L=loops[0];
    if((int)L.size()<3)continue;
    V3 sz=p.mx-p.mn;
    float maxsz=max(sz.x,max(sz.y,sz.z));
    if(maxsz<1e-8f)continue;
    VI S;
    if(!rdp_loop(in,L,p.n,p.origin,eps,S))continue;
    if(S.size()<3)continue;
    V3 axis=fabsf(p.n.x)<0.8f?V3{1,0,0}:V3{0,1,0};
    V3 u=pp_normalize(cross(axis,p.n)),w=cross(p.n,u);
    vector<PP2> q(S.size());
    for(size_t i=0;i<S.size();i++){V3 d=in.p[S[i]]-p.origin;q[i]={dot(d,u),dot(d,w)};}
    if(loop_self_intersect(q))continue;
    VP tri;
    if(!ear(in,S,p.n,p.origin,plane_tol,tri))continue;
    for(int f:p.faces)alive[f]=0;
    add.insert(add.end(),tri.begin(),tri.end());
    accept++;
  }
  if(add.empty()||!accept)return false;
  VP nf;
  for(size_t i=0;i<in.f.size();i++)if(alive[i])nf.push_back(in.f[i]);
  nf.insert(nf.end(),add.begin(),add.end());
  out=in;out.f.swap(nf);
  pp_compact(out);
  return mesh_valid(out);
}

static bool prep3(const PPMesh&in,PPMesh&out,float eps_ratio,int min_faces){
  (void)min_faces;
  prep_set_deadline(2500);
  int nv=(int)in.p.size(),nf=(int)in.f.size();
  if(nv<8||nf<4)return false;
  out=in;
  VV&p=out.p;VP&f=out.f;
  VVI vf(nv);
  for(int i=0;i<nf;i++){vf[f[i].a].push_back(i);vf[f[i].b].push_back(i);vf[f[i].c].push_back(i);}
  VV fn(nf,{0,0,0});
  for(int i=0;i<nf;i++){
    const PPFace&t=f[i];
    V3 n=cross(p[t.b]-p[t.a],p[t.c]-p[t.a]);
    float l=len(n);if(l>1e-20f)fn[i]=n*(1.0f/l);
  }
  unordered_map<uint64_t,VI,KH> e2f;e2f.reserve(nf*2);
  for(int i=0;i<nf;i++){const PPFace&t=f[i];e2f[pp_edge_key(t.a,t.b)].push_back(i);e2f[pp_edge_key(t.b,t.c)].push_back(i);e2f[pp_edge_key(t.c,t.a)].push_back(i);}
  const float crease_dot=cosf(25.0f*3.14159265f/180.0f);
  unordered_set<uint64_t,KH> fe;fe.reserve(e2f.size());
  for(auto&kv:e2f){
    if(kv.second.size()==1){fe.insert(kv.first);continue;}
    if(kv.second.size()==2){
      int f0=kv.second[0],f1=kv.second[1];
      if(len2(fn[f0])>1e-20f&&len2(fn[f1])>1e-20f&&dot(fn[f0],fn[f1])<crease_dot)fe.insert(kv.first);
    }
  }
  if(fe.size()<3)return false;
  VVI adj(nv);
  for(uint64_t k:fe){int a=(int)(k>>32),b=(int)k;adj[a].push_back(b);adj[b].push_back(a);}
  VC seen(nv,0);vector<VI> chains;vector<char> chain_closed;
  for(int v=0;v<nv;v++){
    if((int)adj[v].size()!=1||seen[v])continue;
    VI chain;int cur=v,prev=-1;
    while(cur>=0&&!seen[cur]&&(int)adj[cur].size()>0){
      chain.push_back(cur);seen[cur]=1;
      int next=-1;
      for(int nb:adj[cur])if(nb!=prev&&!seen[nb]){next=nb;break;}
      if((int)adj[cur].size()>2)break;
      prev=cur;cur=next;
      if((int)chain.size()>nv+1)break;
    }
    if(chain.size()>=3){chains.push_back(move(chain));chain_closed.push_back(0);}
  }
  for(int v=0;v<nv;v++){
    if((int)adj[v].size()!=2||seen[v])continue;
    VI chain;int cur=v,prev=-1;
    while(true){
      chain.push_back(cur);seen[cur]=1;
      const VI&nb=adj[cur];int next=(nb[0]==prev)?nb[1]:nb[0];
      if(next==v){chains.push_back(move(chain));chain_closed.push_back(1);break;}
      if(next<0||seen[next]||(int)adj[next].size()!=2)break;
      prev=cur;cur=next;
      if((int)chain.size()>nv+1)break;
    }
  }
  if(chains.empty()) return false;
  V3 mn = p[0], mx = p[0];for(const V3&v:p){mn.x=min(mn.x,v.x);mx.x=max(mx.x,v.x);mn.y=min(mn.y,v.y);mx.y=max(mx.y,v.y);mn.z=min(mn.z,v.z);mx.z=max(mx.z,v.z);}
  float diag=len(mx-mn);if(diag<1e-8f)return false;
  float eps=max(1e-8f,eps_ratio*diag);
  float eps2=eps*eps;
  VC v_alive(nv,1),f_alive(nf,1);
  auto link_ok=[&](int a,int b)->bool{
    if(!v_alive[a]||!v_alive[b])return false;
    unordered_set<int> na,nb;
    for(int fid:vf[a])if(f_alive[fid]){
      const PPFace&t=f[fid];
      if(t.a==a){na.insert(t.b);na.insert(t.c);}else if(t.b==a){na.insert(t.a);na.insert(t.c);}else if(t.c==a){na.insert(t.a);na.insert(t.b);}
    }
    for(int fid:vf[b])if(f_alive[fid]){
      const PPFace&t=f[fid];
      if(t.a==b){nb.insert(t.b);nb.insert(t.c);}else if(t.b==b){nb.insert(t.a);nb.insert(t.c);}else if(t.c==b){nb.insert(t.a);nb.insert(t.b);}
    }
    na.erase(a);na.erase(b);nb.erase(a);nb.erase(b);
    int common=0;for(int x:na)if(nb.count(x))common++;return common==2;
  };
  auto try_collapse=[&](int keep,int rem,V3 np)->bool{
    if(!v_alive[keep]||!v_alive[rem]||keep==rem)return false;
    V3 old=p[keep];
    p[keep]=np;
    bool ok=true;
    int nondeg=0;
    for(int fid:vf[rem]){
      if(!f_alive[fid])continue;
      PPFace t=f[fid];
      if(t.a==rem)t.a=keep;else if(t.b==rem)t.b=keep;else if(t.c==rem)t.c=keep;
      if(t.a==t.b||t.b==t.c||t.c==t.a)continue;
      V3 n=cross(p[t.b]-p[t.a],p[t.c]-p[t.a]);
      if(len2(n)<1e-24f){ok=false;break;}
      nondeg++;
    }
    if(ok){
      for(int fid:vf[keep]){
        if(!f_alive[fid])continue;
        const PPFace&t=f[fid];
        if(t.a==rem||t.b==rem||t.c==rem)continue;
        V3 n=cross(p[t.b]-p[t.a],p[t.c]-p[t.a]);
        if(len2(n)<1e-24f){ok=false;break;}
      }
    }
    p[keep]=old;
    return ok&&nondeg>0;
  };
  auto rdp_points=[&](const vector<V3>&q){
    int n=(int)q.size();VC k(n,0);if(n>=1)k[0]=1;if(n>=1)k[n-1]=1;
    if(n<3)return k;
    function<void(int,int)> go=[&](int ca,int cb){
      if(cb<=ca+1)return;
      float md=-1;int far=-1;
      for(int kk=ca+1;kk<cb;kk++){
        V3 ab=q[cb]-q[ca];float lab2=len2(ab);float dist;
        if(lab2<1e-12f)dist=len2(q[kk]-q[ca]);
        else{float t=max(0.0f,min(1.0f,dot(q[kk]-q[ca],ab)/lab2));V3 closest=q[ca]+ab*t;dist=len2(q[kk]-closest);}
        if(dist>md){md=dist;far=kk;}
      }
      if(md<=eps2)return;
      k[far]=1;go(ca,far);go(far,cb);
    };
    go(0,n-1);return k;
  };
  int total_col=0;
  for(size_t ci=0;ci<chains.size();ci++){
    const VI&c=chains[ci];bool closed=chain_closed[ci];
    if(!prep_ok())break;
    if(c.size()<3)continue;
    int N=(int)c.size();
    VC keep(N,0);
    if(!closed){
      vector<V3> pts;for(int v:c)pts.push_back(p[v]);
      keep=rdp_points(pts);
    }else{
      // closed loop: decimate to keep roughly one vertex every arc length >= 4*eps
      float perim = 0;
      for (int i = 0; i < N; i++) {
        int j = (i + 1) % N; perim += len(p[c[j]] - p[c[i]]);
      }
      int K = max(4, min(N, (int)(perim / max(1e-12f, 4.0f * eps) + 0.5f)));
      if (K >= N) for (int i = 0; i < N; i++) keep[i] = 1;
      else {
        int step = max(1, N / K);
        for (int i = 0; i < N; i += step) keep[i] = 1;
        if (!keep[N - 1]) keep[N - 1] = 1;
      }
    }
    for (int iter = 0; iter < N; iter++) {
      if(!prep_ok())break;
      bool any=false;
      for(int i=0;i<N;i++){
        if(keep[i])continue;
        int b=c[i];if(!v_alive[b])continue;
        // nearest kept in either direction along chain (cyclic)
        int a=-1,dist_a=N;
        for(int d=1;d<N;d++){
          int j1=(i-d+N)%N,j2=(i+d)%N;
          if(keep[j1]&&v_alive[c[j1]]){a=c[j1];dist_a=d;break;}
          if(keep[j2]&&v_alive[c[j2]]){a=c[j2];dist_a=d;break;}
        }
        if(a<0)continue;
        if(!fe.count(pp_edge_key(a,b)))continue;
        if(!link_ok(a,b))continue;
        // next kept after b in direction of a for line projection
        int cnext=-1;
        for(int d=1;d<N;d++){
          int j=(i+d)%N;
          if(keep[j]&&v_alive[c[j]]&&c[j]!=a){cnext=c[j];break;}
          j=(i-d+N)%N;
          if(keep[j]&&v_alive[c[j]]&&c[j]!=a){cnext=c[j];break;}
        }
        V3 mp=(p[a]+p[b])*0.5f;
        if(cnext>=0){V3 line=p[cnext]-p[a];float ld2=len2(line);if(ld2>1e-12f){float t=dot(mp-p[a],line)/ld2;t=max(0.0f,min(1.0f,t));mp=p[a]+line*t;}}
        if(!try_collapse(a,b,mp))continue;
        p[a]=mp;
        for(int fid:vf[b])if(f_alive[fid]){
          PPFace&t=f[fid];
          if(t.a==b)t.a=a;else if(t.b==b)t.b=a;else if(t.c==b)t.c=a;
          if(t.a==t.b||t.b==t.c||t.c==t.a)f_alive[fid]=0;
        }
        for(int fid:vf[b])if(f_alive[fid])vf[a].push_back(fid);
        VI clean;clean.reserve(vf[a].size());for(int fid:vf[a])if(f_alive[fid])clean.push_back(fid);vf[a].swap(clean);
        v_alive[b]=0;total_col++;any=true;
      }
      if(!any)break;
    }
  }
  if(total_col==0)return false;
  VP new_faces;
  for(int i=0;i<nf;i++)if(f_alive[i])new_faces.push_back(f[i]);
  if(new_faces.empty())return false;
  out.f.swap(new_faces);
  pp_compact(out);
  return mesh_valid(out);
}

static bool prep5(const PPMesh&in,PPMesh&out,float cr){
  prep_set_deadline(2500);
  int nv=(int)in.p.size(),nf=(int)in.f.size();
  if(nv<8||nf<4)return false;
  V3 mn=in.p[0],mx=in.p[0];
  for(const V3&v:in.p){
    mn.x=min(mn.x,v.x);mx.x=max(mx.x,v.x);mn.y=min(mn.y,v.y);mx.y=max(mx.y,v.y);mn.z=min(mn.z,v.z);mx.z=max(mx.z,v.z);
  }
  float d=len(mx-mn);if(d<1e-8f)return false;
  float c=max(1e-6f,cr*d),ic=1.0f/c;
  unordered_map<uint64_t,int,KH> cid;cid.reserve(nv);
  VV sum;VI cnt;VI vmap(nv,-1);
  for(int i=0;i<nv;i++){
    uint64_t k=(((uint64_t)(int)floor((in.p[i].x-mn.x)*ic))<<42)|(((uint64_t)(int)floor((in.p[i].y-mn.y)*ic))<<21)|((uint64_t)(int)floor((in.p[i].z-mn.z)*ic));
    auto it=cid.find(k);
    if(it==cid.end()){int id=(int)cid.size();cid[k]=id;vmap[i]=id;sum.push_back(in.p[i]);cnt.push_back(1);}
    else{int id=it->second;vmap[i]=id;sum[id]=sum[id]+in.p[i];cnt[id]++;}
  }
  out.p.resize(cid.size());
  for(size_t i=0;i<out.p.size();i++) out.p[i]=sum[i]*(1.0f/(float)cnt[i]);
  VP f2;f2.reserve(nf);
  unordered_set<uint64_t,KH> seen;seen.reserve(nf);
  for(const PPFace&t:in.f){
    int a=vmap[t.a],b=vmap[t.b],c=vmap[t.c];
    if(a<0||b<0||c<0||a==b||b==c||c==a)continue;
    int x=a,y=b,z=c;if(x>y)swap(x,y);if(y>z)swap(y,z);if(x>y)swap(x,y);
    uint64_t fk=(((uint64_t)x)<<42)|(((uint64_t)y)<<21)|((uint64_t)z);
    if(seen.count(fk))continue;seen.insert(fk);
    f2.push_back({a,b,c});
  }
  out.f.swap(f2);
  return mesh_valid(out);
}

static bool mesh_to_buffer(const PPMesh&m,VC&out){
  out.clear();
  char line[96];int n;
  n=snprintf(line,sizeof(line),"%d %d\n",(int)m.p.size(),(int)m.f.size());
  out.insert(out.end(),line,line+n);
  for(const V3&v:m.p){
    n=snprintf(line,sizeof(line),"v %.10g %.10g %.10g\n",v.x,v.y,v.z);
    out.insert(out.end(),line,line+n);
  }
  for(const PPFace&t:m.f){
    n=snprintf(line,sizeof(line),"f %d %d %d\n",t.a+1,t.b+1,t.c+1);
    out.insert(out.end(),line,line+n);
  }
  return !out.empty();
}

// Planar patch full replacement on the ORIGINAL mesh, before the baseline.
// Processes one patch at a time and fully rebuilds adjacency after each edit.
static bool prep_original(const PPMesh&in,PPMesh&out,float eps_ratio,int min_faces){
  prep_set_deadline(2500);
  out=in;
  if(in.f.size()<4||in.p.size()<4)return false;
  Adj A;badj(out,A);
  if(A.diag<1e-12f||!prep_ok())return false;
  float plane_tol=max(1e-8f,5e-5f*A.diag);
  float eps=max(1e-8f,eps_ratio*A.diag);
  bool any=false;
  const int max_iters=64;
  int total_found=0,total_accept=0;
  for(int iters=0;iters<max_iters&&prep_ok();++iters){
    VI pid;vector<Pat> patches;
    grow(out,A,0.9992f,plane_tol,pid,patches,min_faces);
    if(patches.empty())break;
    total_found+=(int)patches.size();
    vector<size_t> order(patches.size());iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[&](size_t i,size_t j){return patches[i].faces.size()>patches[j].faces.size();});
    bool progressed=false;
    for(size_t idx:order){
      if(!prep_ok())break;
      const Pat&p=patches[idx];
      VVI loops;
      if(!bloops(out,A,p,pid,loops))continue;
      if(loops.size()!=1)continue;
      const VI&L=loops[0];
      if((int)L.size()<3)continue;
      V3 sz=p.mx-p.mn;float maxsz=max(sz.x,max(sz.y,sz.z));
      if(maxsz<1e-8f)continue;
      const VI&S=L;
      V3 axis=fabsf(p.n.x)<0.8f?V3{1,0,0}:V3{0,1,0};
      V3 u=pp_normalize(cross(axis,p.n)),w=cross(p.n,u);
      vector<PP2> q(S.size());
      for(size_t i=0;i<S.size();++i){
        V3 d=out.p[S[i]]-p.origin;q[i]={dot(d,u),dot(d,w)};
      }
      if(loop_self_intersect(q))continue;
      VP tri;
      if(!ear(out,S,p.n,p.origin,plane_tol,tri))continue;
      VC alive(out.f.size(),1);
      for(int f:p.faces)alive[f]=0;
      VP nf;nf.reserve(out.f.size()-p.faces.size()+tri.size());
      for(size_t i=0;i<out.f.size();++i)if(alive[i])nf.push_back(out.f[i]);
      nf.insert(nf.end(),tri.begin(),tri.end());
      PPMesh trial=out;trial.f.swap(nf);
      pp_compact(trial);
      if(!mesh_valid(trial))continue;
      if(trial.p.size()>=out.p.size())continue;
      out.p.swap(trial.p);out.f.swap(trial.f);
      any=true;progressed=true;total_accept++;
      badj(out,A);
      if(A.diag<1e-12f)return any;
      break;
    }
    if(!progressed)break;
  }
  fprintf(stderr,"prep_original summary: found=%d accept=%d final_v=%zu final_f=%zu\n",total_found,total_accept,out.p.size(),out.f.size());
  return any;
}

#ifndef TEST_PREP3
int main(){
  VC input;slurp(input);
  PPMesh orig;if(!parse(input,orig)){fwrite(input.data(),1,input.size(),stdout);return 0;}

  // Safe fallback: baseline on the original mesh.
  PPMesh base_orig;
  if(!baseline(input,base_orig)){pp_write(orig);return 0;}
  if(base_orig.p.size()<4||base_orig.f.size()<4){pp_write(base_orig);return 0;}
  if(!mesh_valid(base_orig)){fprintf(stderr,"base_orig invalid, falling back to original\n");pp_write(orig);return 0;}
  V320Proxy bp=v320_proxy(orig,base_orig);
  const PPMesh* best=&base_orig;size_t best_v=base_orig.p.size();

  auto consider=[&](PPMesh& cand){
    if(cand.p.size()<4||cand.f.size()<1)return;
    if(!mesh_valid(cand))return;
    V320Proxy p=v320_proxy(orig,cand);
    if(p.sil>=bp.sil-.002f&&p.ncos>=bp.ncos-.002f&&p.score>=bp.score-.005f&&cand.p.size()<best_v){
      best=&cand;best_v=cand.p.size();bp=p;
    }
  };

  // Try planar patch replacement on the original mesh, then run baseline again.
  // Only attempt this on moderate-size inputs to stay within the time limit.
  bool have_patched=false;
  PPMesh patched,base_patched;
  if(orig.p.size()<=50000){
    if(prep_original(orig,patched,1e-4f,64) && mesh_valid(patched) && patched.p.size()<orig.p.size()){
      consider(patched);
      VC patched_input;
      if(mesh_to_buffer(patched,patched_input) && baseline(patched_input,base_patched) &&
         base_patched.p.size()>=4 && base_patched.f.size()>=4){
        consider(base_patched);
      }
      have_patched=true;
    }
  }
  if(!have_patched){
    fprintf(stderr,"prep_original: not used or not better; orig_v=%zu base_orig_v=%zu score=%.5f\n",
            orig.p.size(),base_orig.p.size(),bp.score);
  }else{
    fprintf(stderr,"prep_original: used; orig_v=%zu patched_v=%zu best_v=%zu score=%.5f\n",
            orig.p.size(),patched.p.size(),best_v,bp.score);
  }

  // Portfolio post-passes on the selected base.
  PPMesh c1,c2,c3;
  if(best_v<=25000){
    if(prep2(*best,c1,1e-4f,64)){pp_compact(c1);consider(c1);}
    if(prep2(*best,c2,5e-5f,64)){pp_compact(c2);consider(c2);}
    if(prep3(*best,c3,5e-5f,64)){pp_compact(c3);consider(c3);}
  }
  pp_write(*best);return 0;
}
#endif
