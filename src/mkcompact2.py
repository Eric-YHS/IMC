from pathlib import Path
code=r'''// IMC 2026 qem_v400 - Feature-Patch Remesher (0623.md Phase 2 first landing).
#define _CRT_SECURE_NO_WARNINGS
#define QEM_V320_ENTRYPOINT qem_v370_baseline_main
#include "qem_v370.cpp"
#undef QEM_V320_ENTRYPOINT

static bool slurp(vector<char>& out){
 out.clear();char tmp[1<<16];size_t n;
 while((n=fread(tmp,1,sizeof(tmp),stdin))>0)out.insert(out.end(),tmp,tmp+n);
 return !out.empty();
}
static bool parse(const vector<char>& buf,PPMesh& m){
 FILE*f=tmpfile();if(!f)return false;
 fwrite(buf.data(),1,buf.size(),f);fflush(f);rewind(f);
 bool ok=pp_read_mesh(f,m);fclose(f);return ok;
}
static bool baseline(const vector<char>& input,PPMesh& out){
 FILE*in=tmpfile(),*cap=tmpfile();
 if(!in||!cap){if(in)fclose(in);if(cap)fclose(cap);return false;}
 fwrite(input.data(),1,input.size(),in);fflush(in);rewind(in);
 int si=PP_DUP(PP_FILENO(stdin)),so=PP_DUP(PP_FILENO(stdout));
 bool ok=(si>=0&&so>=0);
 if(ok)ok=(PP_DUP2(PP_FILENO(in),PP_FILENO(stdin))>=0);
 if(ok)ok=(PP_DUP2(PP_FILENO(cap),PP_FILENO(stdout))>=0);
 int rc=-1;if(ok){rc=qem_v370_baseline_main();fflush(stdout);}
 if(si>=0){PP_DUP2(si,PP_FILENO(stdin));PP_CLOSE(si);}
 if(so>=0){PP_DUP2(so,PP_FILENO(stdout));PP_CLOSE(so);}
 fclose(in);if(rc!=0||!ok){fclose(cap);return false;}
 rewind(cap);bool r=pp_read_mesh(cap,out);fclose(cap);return r;
}

struct Adj{vector<V3> fn;vector<float> fa;vector<vector<int>> fadj;unordered_map<uint64_t,PPEdge,KH> edges;float diag=0;};
static void badj(const PPMesh& m,Adj& A){
 int nf=(int)m.f.size();
 A.fn.resize(nf);A.fa.resize(nf);A.fadj.assign(nf,{});A.edges.clear();
 for(int i=0;i<nf;i++){
  const PPFace& t=m.f[i];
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
 for(const auto& kv:A.edges){
  const PPEdge& e=kv.second;
  int f0=e.face[0],f1=e.face[1];if(A.fa[f0]<=0||A.fa[f1]<=0)continue;
  A.fadj[f0].push_back(f1);A.fadj[f1].push_back(f0);
 }
 V3 mn=m.p[0],mx=m.p[0];for(const V3& v:m.p){
  mn.x=min(mn.x,v.x);mx.x=max(mx.x,v.x);mn.y=min(mn.y,v.y);mx.y=max(mx.y,v.y);mn.z=min(mn.z,v.z);mx.z=max(mx.z,v.z);
 }
 A.diag=len(mx-mn);
}

struct Pat{vector<int> faces;V3 n{0,0,0};V3 origin;};
static void grow(const PPMesh& m,const Adj& A,float dot_gate,float plane_tol,vector<int>& pid,vector<Pat>& patches,int min_faces){
 int nf=(int)m.f.size();pid.assign(nf,-1);patches.clear();
 for(int seed=0;seed<nf;seed++){
  if(A.fa[seed]<=0||pid[seed]>=0)continue;
  int id=(int)patches.size();patches.emplace_back();
  Pat& p=patches.back();
  V3 sum_n=A.fn[seed]*A.fa[seed],sum_c=m.p[m.f[seed].a]*A.fa[seed];float sum_a=A.fa[seed];
  p.n=A.fn[seed];p.origin=m.p[m.f[seed].a];vector<int> todo(1,seed);pid[seed]=id;
  while(!todo.empty()){
   int f=todo.back();todo.pop_back();p.faces.push_back(f);
   for(int g:A.fadj[f])if(pid[g]<0&&A.fa[g]>0){
    V3 cur_n=pp_normalize(sum_n),cur_o=sum_c*(1.0f/max(sum_a,1e-12f));
    const PPFace&t=m.f[g];
    float r=max(fabsf(dot(m.p[t.a]-cur_o,cur_n)),max(fabsf(dot(m.p[t.b]-cur_o,cur_n)),fabsf(dot(m.p[t.c]-cur_o,cur_n))));
    if(dot(A.fn[g],cur_n)<dot_gate||r>plane_tol)continue;
    pid[g]=id;todo.push_back(g);sum_n=sum_n+A.fn[g]*A.fa[g];sum_c=sum_c+m.p[m.f[g].a]*A.fa[g];sum_a+=A.fa[g];
   }
  }
  p.n=pp_normalize(sum_n);p.origin=sum_c*(1.0f/max(sum_a,1e-12f));
  if((int)p.faces.size()<min_faces){for(int f:p.faces)pid[f]=-1;p.faces.clear();}
 }
}

static bool bloops(const PPMesh& m,const Adj& A,const Pat& p,const vector<int>& pid,vector<vector<int>>& loops){
 loops.clear();
 vector<uint64_t> bedge;
 for(int f:p.faces){
  const PPFace&t=m.f[f];int v[3]={t.a,t.b,t.c};
  for(int k=0;k<3;k++){
   uint64_t kc=pp_edge_key(v[k],v[(k+1)%3]);
   auto it=A.edges.find(kc);if(it==A.edges.end())continue;
   const PPEdge& e=it->second;
   bool b=(e.n!=2);
   if(!b){int o=(e.face[0]==f)?e.face[1]:e.face[0];b=(o<0||pid[o]!=pid[f]);}
   if(b)bedge.push_back(kc);
  }
 }
 sort(bedge.begin(),bedge.end());bedge.erase(unique(bedge.begin(),bedge.end()),bedge.end());
 int nv=(int)m.p.size();
 vector<vector<int>> adj(nv);
 for(uint64_t k:bedge){int a=(int)(k>>32),b=(int)k;adj[a].push_back(b);adj[b].push_back(a);}
 vector<char> seen(nv,0);
 for(int s=0;s<nv;s++)if(!seen[s]&&!adj[s].empty()){
  vector<int> loop;int cur=s,prev=-1;
  while(true){
   loop.push_back(cur);seen[cur]=1;
   const vector<int>& nb=adj[cur];int next=-1;
   for(int x:nb)if(x!=prev){next=x;break;}
   if(next<0||next==s)break;
   if(seen[next])return false;
   prev=cur;cur=next;if((int)loop.size()>nv+1)return false;
  }
  if(loop.size()>=3)loops.push_back(move(loop));
 }
 return true;
}

static bool ear(const PPMesh& m,const vector<int>& loop,const V3& pn,const V3& po,float plane_tol,vector<PPFace>& out){
 if(loop.size()<3)return false;
 V3 axis=fabsf(pn.x)<0.8f?V3{1,0,0}:V3{0,1,0};
 V3 u=pp_normalize(cross(axis,pn)),w=cross(pn,u);
 vector<PP2> q(loop.size());
 for(size_t i=0;i<loop.size();i++){V3 d=m.p[loop[i]]-po;if(fabsf(dot(d,pn))>plane_tol)return false;q[i]={dot(d,u),dot(d,w)};}
 double A=0;for(size_t i=0;i<q.size();i++)A+=q[i].x*q[(i+1)%q.size()].y-q[i].y*q[(i+1)%q.size()].x;if(fabs(A)<1e-16)return false;
 int orient=A>0?1:-1;vector<int> rem(loop.size());for(size_t i=0;i<rem.size();i++)rem[i]=(int)i;vector<PPFace> tmp;tmp.reserve(loop.size()-2);
 while(rem.size()>3){
  bool cut=false;
  for(size_t k=0;k<rem.size();k++){
   int ia=rem[(k+rem.size()-1)%rem.size()],ib=rem[k],ic=rem[(k+1)%rem.size()];
   if(pp_cross2(q[ia],q[ib],q[ic])*orient<=1e-12)continue;
   bool in=false;for(int id:rem)if(id!=ia&&id!=ib&&id!=ic&&pp_inside_or_edge(q[id],q[ia],q[ib],q[ic],orient)){in=true;break;}
   if(in)continue;
   tmp.push_back({loop[ia],loop[ib],loop[ic]});rem.erase(rem.begin()+k);cut=true;break;
  }
  if(!cut)return false;
 }
 tmp.push_back({loop[rem[0]],loop[rem[1]],loop[rem[2]]});
 for(PPFace& t:tmp){V3 n=cross(m.p[t.b]-m.p[t.a],m.p[t.c]-m.p[t.a]);if(len2(n)<1e-24f)return false;if(dot(n,pn)<0)swap(t.b,t.c);}
 out.insert(out.end(),tmp.begin(),tmp.end());return true;
}

static bool prep(PPMesh& m){
 if(m.p.size()<4||m.f.size()<4)return false;
 Adj A;badj(m,A);
 float plane_tol=max(1e-8f,5e-5f*A.diag);
 vector<int> pid;vector<Pat> patches;
 grow(m,A,0.9992f,plane_tol,pid,patches,64);
 if(patches.empty())return false;
 vector<char> alive(m.f.size(),1);vector<PPFace> add;
 for(const Pat& p:patches){
  vector<vector<int>> loops;
  if(!bloops(m,A,p,pid,loops)||loops.size()!=1)continue;
  const vector<int>& L=loops[0];
  vector<PPFace> tri;if(!ear(m,L,p.n,p.origin,plane_tol,tri))continue;
  for(int f:p.faces)alive[f]=0;add.insert(add.end(),tri.begin(),tri.end());
 }
 if(add.empty())return false;
 vector<PPFace> nf;nf.reserve(add.size()+m.f.size()/2);
 for(size_t i=0;i<m.f.size();i++)if(alive[i])nf.push_back(m.f[i]);
 nf.insert(nf.end(),add.begin(),add.end());m.f.swap(nf);pp_compact(m);return true;
}

int main(){
 vector<char> input;if(!slurp(input))return 1;
 PPMesh orig;if(!parse(input,orig)){fwrite(input.data(),1,input.size(),stdout);return 0;}
 PPMesh base;if(!baseline(input,base)){pp_write(orig);return 0;}
 if(base.p.size()<4||base.f.size()<4){pp_write(orig);return 0;}
 V320Proxy bp=v320_proxy(orig,base);
 const PPMesh* best=&base;size_t best_v=base.p.size();
 auto consider=[&](PPMesh& cand){
  if(cand.p.size()<4||cand.f.size()<4)return;
  V320Proxy p=v320_proxy(orig,cand);
  if(p.sil>=bp.sil-.002f&&p.ncos>=bp.ncos-.002f&&p.score>=bp.score-.005f&&cand.p.size()<best_v){best=&cand;best_v=cand.p.size();}
 };
 PPMesh c1=base;
 if(prep(c1)){v320_crease_and_govern(c1);pp_compact(c1);consider(c1);}
 pp_write(*best);return 0;
}
'''
Path('qem_v400.cpp').write_text(code)
print('v2 written',len(code))
