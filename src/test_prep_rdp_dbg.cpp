// test prep with RDP boundary simplification
#define _CRT_SECURE_NO_WARNINGS
#define _GNU_SOURCE
#include <unistd.h>
#define QEM_V320_ENTRYPOINT qem_v391_baseline_main
#include "qem_v391.cpp"
#undef QEM_V320_ENTRYPOINT
using M=unordered_map<uint64_t,PPEdge,KH>;
using VI=vector<int>;
using VVI=vector<VI>;
using VF=vector<float>;
using VV=vector<V3>;
using VC=vector<char>;
using VP=vector<PPFace>;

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
  int n2=0,fadjtot=0;
  for(const auto&kv:A.edges)if(kv.second.n==2)n2++;
  for(const auto&x:A.fadj)fadjtot+=x.size();
  fprintf(stderr,"badj edges n2=%d fadjtot=%d\n",n2,fadjtot);
}

struct Pat{VI faces;V3 n{0,0,0};V3 origin;};

static void grow(const PPMesh&m,const Adj&A,float dot_gate,float plane_tol,VI&pid,vector<Pat>&patches,int min_faces){
  int nf=(int)m.f.size();pid.assign(nf,-1);patches.clear();
  int merged=0;
  for(int seed=0;seed<nf;seed++){
    if(A.fa[seed]<=0||pid[seed]>=0)continue;
    int id=(int)patches.size();patches.emplace_back();
    Pat&p=patches.back();
    V3 sum_n=A.fn[seed]*A.fa[seed],sum_c=m.p[m.f[seed].a]*A.fa[seed];float sum_a=A.fa[seed];
    p.n=A.fn[seed];p.origin=m.p[m.f[seed].a];VI todo(1,seed);pid[seed]=id;
    while(!todo.empty()){
      int f=todo.back();todo.pop_back();p.faces.push_back(f);
      for(int g:A.fadj[f])if(pid[g]<0&&A.fa[g]>0){
        V3 cur_n=pp_normalize(sum_n),cur_o=sum_c*(1.0f/max(sum_a,1e-12f));
        const PPFace&t=m.f[g];
        float r=max(fabsf(dot(m.p[t.a]-cur_o,cur_n)),max(fabsf(dot(m.p[t.b]-cur_o,cur_n)),fabsf(dot(m.p[t.c]-cur_o,cur_n))));
        if(dot(A.fn[g],cur_n)<dot_gate||r>plane_tol)continue;
        pid[g]=id;todo.push_back(g);sum_n=sum_n+A.fn[g]*A.fa[g];sum_c=sum_c+m.p[m.f[g].a]*A.fa[g];sum_a+=A.fa[g];
        merged++;
      }
    }
    p.n=pp_normalize(sum_n);p.origin=sum_c*(1.0f/max(sum_a,1e-12f));
    if((int)p.faces.size()<min_faces){for(int f:p.faces)pid[f]=-1;p.faces.clear();}
  }
  fprintf(stderr,"grow merged=%d patches=%d patch sizes",merged,(int)patches.size());
  for(auto&p:patches)fprintf(stderr," %d",(int)p.faces.size());
  fprintf(stderr,"\n");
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

static void rdp_recurse(const VI&loop,const vector<PP2>&q,int a,int b,double eps2,VC&keep){
  if(b<=a+1)return;
  double md=-1;int far=-1;
  for(int i=a+1;i<b;i++){
    double d=rdp_dist2(q[loop[i]],q[loop[a]],q[loop[b]]);
    if(d>md){md=d;far=i;}
  }
  if(md<=eps2)return;
  keep[far]=1;
  rdp_recurse(loop,q,a,far,eps2,keep);
  rdp_recurse(loop,q,far,b,eps2,keep);
}

static bool rdp_loop(const PPMesh&m,const VI&loop,const V3&pn,const V3&po,float eps,VI&out){
  int n=(int)loop.size();if(n<3)return false;
  V3 axis=fabsf(pn.x)<0.8f?V3{1,0,0}:V3{0,1,0};
  V3 u=pp_normalize(cross(axis,pn)),w=cross(pn,u);
  vector<PP2> q(n);
  for(int i=0;i<n;i++){V3 d=m.p[loop[i]]-po;q[i]={dot(d,u),dot(d,w)};}
  // find diameter pair to cut the closed loop
  double best=-1;int si=0,sj=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    double dx=q[i].x-q[j].x,dy=q[i].y-q[j].y,d2=dx*dx+dy*dy;
    if(d2>best){best=d2;si=i;sj=j;}
  }
  double eps2=(double)eps*eps;
  auto chain=[&](int a,int b)->VI{
    if(a==b)return {};
    int len=(b>=a)?(b-a+1):(n-a+b+1);
    VC keep(len,0);keep[0]=keep[len-1]=1;
    function<void(int,int)> go=[&](int ca,int cb){
      if(cb<=ca+1)return;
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
  unordered_map<uint64_t,int,KH> ec;ec.reserve(m.f.size()*3);
  for(const PPFace&t:m.f){
    if(t.a==t.b||t.b==t.c||t.c==t.a)return false;
    V3 n=cross(m.p[t.b]-m.p[t.a],m.p[t.c]-m.p[t.a]);if(len2(n)<1e-24f)return false;
    uint64_t k1=pp_edge_key(t.a,t.b),k2=pp_edge_key(t.b,t.c),k3=pp_edge_key(t.c,t.a);
    if(++ec[k1]>2)return false;if(++ec[k2]>2)return false;if(++ec[k3]>2)return false;
  }
  return true;
}

static bool prep2(const PPMesh&in,PPMesh&out,float eps_ratio,int min_faces){
  Adj A;badj(in,A);
  float plane_tol=max(1e-8f,5e-5f*A.diag),eps=max(1e-8f,eps_ratio*A.diag);
  VI pid;vector<Pat>patches;
  grow(in,A,0.9992f,plane_tol,pid,patches,min_faces);
  fprintf(stderr,"prep2: patches=%d\n",(int)patches.size());
  VC alive(in.f.size(),1);VP add;
  int accept=0;
  for(const Pat&p:patches){
    VVI loops;
    if(!bloops(in,A,p,pid,loops)){fprintf(stderr,"patch %d bloops failed\n",accept);continue;}
    if(loops.size()!=1){fprintf(stderr,"patch loops=%d\n",(int)loops.size());continue;}
    const VI&L=loops[0];
    fprintf(stderr,"patch loop size=%d\n",(int)L.size());
    for(size_t i=0;i<L.size()&&i<20;i++)fprintf(stderr," L[%d]=%d (%.4f %.4f)\n",(int)i,L[i],in.p[L[i]].x,in.p[L[i]].y);
    for(size_t i=45;i<=55&&i<L.size();i++)fprintf(stderr," L[%d]=%d (%.4f %.4f)\n",(int)i,L[i],in.p[L[i]].x,in.p[L[i]].y);
    for(size_t i=95;i<=105&&i<L.size();i++)fprintf(stderr," L[%d]=%d (%.4f %.4f)\n",(int)i,L[i],in.p[L[i]].x,in.p[L[i]].y);
    for(size_t i=L.size()-10;i<L.size();i++)fprintf(stderr," L[%d]=%d (%.4f %.4f)\n",(int)i,L[i],in.p[L[i]].x,in.p[L[i]].y);
    VI S;
    if(!rdp_loop(in,L,p.n,p.origin,eps,S)){fprintf(stderr,"rdp failed\n");continue;}
    fprintf(stderr,"rdp S size=%d\n",(int)S.size());
    for(size_t i=0;i<S.size();i++)fprintf(stderr," S[%d]=%d (%.4f %.4f)\n",(int)i,S[i],in.p[S[i]].x,in.p[S[i]].y);
    if(S.size()<3){fprintf(stderr,"rdp size=%d\n",(int)S.size());continue;}
    V3 axis=fabsf(p.n.x)<0.8f?V3{1,0,0}:V3{0,1,0};
    V3 u=pp_normalize(cross(axis,p.n)),w=cross(p.n,u);
    vector<PP2> q(S.size());
    for(size_t i=0;i<S.size();i++){V3 d=in.p[S[i]]-p.origin;q[i]={dot(d,u),dot(d,w)};}
    if(loop_self_intersect(q)){
      fprintf(stderr,"loop coords (first 20):\n");
      for(size_t i=0;i<S.size()&&i<20;i++)fprintf(stderr," %d: %.6f %.6f\n",S[i],q[i].x,q[i].y);
      continue;
    }
    VP tri;
    if(!ear(in,S,p.n,p.origin,plane_tol,tri)){fprintf(stderr,"ear failed\n");continue;}
    for(int f:p.faces)alive[f]=0;
    add.insert(add.end(),tri.begin(),tri.end());
    accept++;
  }
  fprintf(stderr,"prep2 accept=%d add=%d\n",accept,(int)add.size());
  if(add.empty()||!accept)return false;
  VP nf;
  for(size_t i=0;i<in.f.size();i++)if(alive[i])nf.push_back(in.f[i]);
  nf.insert(nf.end(),add.begin(),add.end());
  out=in;out.f.swap(nf);
  pp_compact(out);
  bool ok=mesh_valid(out);
  fprintf(stderr,"mesh_valid=%d\n",ok);
  return ok;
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

int main(int argc,char**argv){
  VC buf;slurp(buf);
  PPMesh m;if(!parse(buf,m)){fprintf(stderr,"read fail\n");return 1;}
  fprintf(stderr,"in %zu v %zu f\n",m.p.size(),m.f.size());
  PPMesh before=m;
  float eps=argc>1?(float)atof(argv[1]):1e-4f;
  int minf=argc>2?atoi(argv[2]):64;
  PPMesh out;
  if(!prep2(m,out,eps,minf)){fprintf(stderr,"prep failed\n");pp_write(m);return 0;}
  pp_compact(out);
  fprintf(stderr,"prep out %zu v %zu f\n",out.p.size(),out.f.size());
  V320Proxy p=v320_proxy(before,out);
  fprintf(stderr,"proxy score=%.5f sil=%.5f ne=%.5f de=%.5f ncos=%.5f worst=%.5f\n",p.score,p.sil,p.ne,p.de,p.ncos,p.worst);
  pp_write(out);return 0;
}
