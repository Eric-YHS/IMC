// same includes and load as before, plus full qem_simplify with debug prints
#include "Eigen/Dense"
#include "Eigen/Geometry"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <string>
#include <vector>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <cstring>
#include <iostream>
#include <functional>

using namespace std;
using MeshV = Eigen::Matrix<double, Eigen::Dynamic, 3, Eigen::RowMajor>;
using MeshF = Eigen::Matrix<int,    Eigen::Dynamic, 3, Eigen::RowMajor>;
static MeshV V; static MeshF F;
struct Quadric { double a,b,c,d,e,f,g,h,i,j; Quadric():a(0),b(0),c(0),d(0),e(0),f(0),g(0),h(0),i(0),j(0){} Quadric(double n[4]){a=n[0]*n[0];b=n[0]*n[1];c=n[0]*n[2];d=n[0]*n[3];e=n[1]*n[1];f=n[1]*n[2];g=n[1]*n[3];h=n[2]*n[2];i=n[2]*n[3];j=n[3]*n[3];} Quadric operator+(const Quadric& o) const{Quadric r;r.a=a+o.a;r.b=b+o.b;r.c=c+o.c;r.d=d+o.d;r.e=e+o.e;r.f=f+o.f;r.g=g+o.g;r.h=h+o.h;r.i=i+o.i;r.j=j+o.j;return r;} Quadric& operator+=(const Quadric& o){a+=o.a;b+=o.b;c+=o.c;d+=o.d;e+=o.e;f+=o.f;g+=o.g;h+=o.h;i+=o.i;j+=o.j;return*this;} double eval(double x,double y,double z)const{return a*x*x+2*b*x*y+2*c*x*z+2*d*x+e*y*y+2*f*y*z+2*g*y+h*z*z+2*i*z+j;} };
struct Edge{int v0,v1;Edge(int a,int b):v0(min(a,b)),v1(max(a,b)){} bool operator==(const Edge& o)const{return v0==o.v0&&v1==o.v1;}};
struct EdgeHash{size_t operator()(const Edge& e)const{return((size_t)e.v0<<32)^(size_t)e.v1;}};
static vector<char> slurp_stdin(){vector<char> buf;buf.reserve(1<<27);char chunk[1<<16];size_t n;while((n=fread(chunk,1,sizeof(chunk),stdin))>0)buf.insert(buf.end(),chunk,chunk+n);buf.push_back('\0');return buf;}
static void load_obj(){auto buf=slurp_stdin();char*p=buf.data();long nv=strtol(p,&p,10),nf=strtol(p,&p,10);V.resize(nv,3);F.resize(nf,3);for(long i=0;i<nv;++i){while(*p==' '||*p=='\n'||*p=='\r'||*p=='\t')++p;++p;V(i,0)=strtod(p,&p);V(i,1)=strtod(p,&p);V(i,2)=strtod(p,&p);}for(long i=0;i<nf;++i){while(*p==' '||*p=='\n'||*p=='\r'||*p=='\t')++p;++p;F(i,0)=(int)strtol(p,&p,10)-1;F(i,1)=(int)strtol(p,&p,10)-1;F(i,2)=(int)strtol(p,&p,10)-1;}}
static void save_obj(){string out;out.reserve((size_t)V.rows()*40+(size_t)F.rows()*24+32);char line[96];out.append(line,snprintf(line,sizeof line,"%ld %ld\n",(long)V.rows(),(long)F.rows()));for(Eigen::Index i=0;i<V.rows();++i)out.append(line,snprintf(line,sizeof line,"v %.10g %.10g %.10g\n",V(i,0),V(i,1),V(i,2)));for(Eigen::Index i=0;i<F.rows();++i)out.append(line,snprintf(line,sizeof line,"f %d %d %d\n",F(i,0)+1,F(i,1)+1,F(i,2)+1));fwrite(out.data(),1,out.size(),stdout);}

int main(int argc,char**argv){
    load_obj();
    double target_ratio = argc>1?atof(argv[1]):0.1;
    long orig_v=V.rows(),orig_f=F.rows();
    long target_v=max(4L,(long)(orig_v*target_ratio));
    cerr<<"target_v="<<target_v<<endl;
    vector<vector<int>> vf(orig_v);
    for(int i=0;i<orig_f;++i){vf[F(i,0)].push_back(i);vf[F(i,1)].push_back(i);vf[F(i,2)].push_back(i);}
    vector<Quadric> quadrics(orig_v);
    for(int fi=0;fi<orig_f;++fi){Eigen::RowVector3d a=V.row(F(fi,0)),b=V.row(F(fi,1)),c=V.row(F(fi,2));Eigen::RowVector3d n=(b-a).cross(c-a);double area=n.norm();if(area<1e-15)continue;n/=area;double d_plane=-n.dot(a);double plane[4]={n.x(),n.y(),n.z(),d_plane};Quadric q(plane);double w=area*0.5;q.a*=w;q.b*=w;q.c*=w;q.d*=w;q.e*=w;q.f*=w;q.g*=w;q.h*=w;q.i*=w;q.j*=w;quadrics[F(fi,0)]+=q;quadrics[F(fi,1)]+=q;quadrics[F(fi,2)]+=q;}
    struct Collapse{double cost;int v0,v1;Eigen::RowVector3d target;bool operator<(const Collapse& o)const{return cost>o.cost;}};
    vector<double> best_cost(orig_v,1e100);vector<int> alive(orig_v,1);vector<int> rep(orig_v);for(int i=0;i<orig_v;++i)rep[i]=i;
    function<int(int)> find=[&](int x)->int{while(rep[x]!=x){rep[x]=rep[rep[x]];x=rep[x];}return x;};
    auto edge_cost=[&](int v0,int v1)->Collapse{Collapse c;c.v0=v0;c.v1=v1;Quadric Q=quadrics[v0]+quadrics[v1];Eigen::Matrix3d A;A<<Q.a,Q.b,Q.c,Q.b,Q.e,Q.f,Q.c,Q.f,Q.h;Eigen::Vector3d b_vec(-Q.d,-Q.g,-Q.i);Eigen::RowVector3d best_pos;double cost_val;Eigen::FullPivLU<Eigen::Matrix3d> lu(A);if(lu.isInvertible()){Eigen::Vector3d opt=lu.solve(b_vec);best_pos=opt;cost_val=Q.eval(opt.x(),opt.y(),opt.z());}else{Eigen::RowVector3d mp=(V.row(v0)+V.row(v1))*0.5;double c_mid=Q.eval(mp.x(),mp.y(),mp.z());double c_v0=Q.eval(V(v0,0),V(v0,1),V(v0,2));double c_v1=Q.eval(V(v1,0),V(v1,1),V(v1,2));if(c_mid<=c_v0&&c_mid<=c_v1){best_pos=mp;cost_val=c_mid;}else if(c_v0<=c_v1){best_pos=V.row(v0);cost_val=c_v0;}else{best_pos=V.row(v1);cost_val=c_v1;}}if(cost_val<0)cost_val=0;c.target=best_pos;c.cost=cost_val;return c;};
    priority_queue<Collapse> heap;{unordered_set<Edge,EdgeHash> seen;for(int fi=0;fi<orig_f;++fi)for(int k=0;k<3;++k){int a=F(fi,k),b=F(fi,(k+1)%3);Edge e(a,b);if(seen.count(e))continue;seen.insert(e);Collapse c=edge_cost(a,b);if(c.cost<best_cost[a]||c.cost<best_cost[b]){best_cost[a]=min(best_cost[a],c.cost);best_cost[b]=min(best_cost[b],c.cost);heap.push(c);}}}
    cerr<<"heap size="<<heap.size()<<endl;
    auto safe_to_collapse=[&](int v0,int v1)->bool{
        unordered_set<int> v0_faces(vf[v0].begin(),vf[v0].end());
        vector<int> v1_only;for(int fi:vf[v1])if(!v0_faces.count(fi))v1_only.push_back(fi);
        for(int fi:v1_only){
            for(int k=0;k<3;++k)if(F(fi,k)==v1){
                int n0=F(fi,(k+1)%3),n1=F(fi,(k+2)%3);
                auto cnt=[&](int x)->int{int c=0;for(int fj:vf[v0]){if(fj==fi)continue;bool has_v0=false,has_x=false;for(int j=0;j<3;++j){if(F(fj,j)==v0)has_v0=true;if(F(fj,j)==x)has_x=true;}if(has_v0&&has_x)c++;}return c;};
                if(cnt(n0)>=2||cnt(n1)>=2)return false;
            }
        }
        return true;
    };
    long current_v=orig_v;int iter=0;
    while(current_v>target_v&&!heap.empty()){
        Collapse c=heap.top();heap.pop();iter++;
        int rv0=find(c.v0),rv1=find(c.v1);
        if(rv0==rv1){cerr<<"iter "<<iter<<" same rep skip\n";continue;}
        if(!alive[rv0]||!alive[rv1]){cerr<<"iter "<<iter<<" not alive skip\n";continue;}
        if(c.cost>best_cost[rv0]&&c.cost>best_cost[rv1]){cerr<<"iter "<<iter<<" stale skip\n";continue;}
        if(rv0>rv1)swap(rv0,rv1);
        cerr<<"iter "<<iter<<" try collapse "<<rv0<<"-"<<rv1<<" cost="<<c.cost<<endl;
        if(!safe_to_collapse(rv0,rv1)){cerr<<"iter "<<iter<<" unsafe\n";continue;}
        cerr<<"iter "<<iter<<" collapse OK "<<rv0<<"-"<<rv1<<endl;
        V.row(rv0)=c.target;quadrics[rv0]+=quadrics[rv1];alive[rv1]=0;rep[rv1]=rv0;
        for(int fi:vf[rv1]){for(int k=0;k<3;++k)if(F(fi,k)==rv1)F(fi,k)=rv0;bool found=false;for(int fj:vf[rv0])if(fj==fi){found=true;break;}if(!found)vf[rv0].push_back(fi);}
        vector<int> new_vf;for(int fi:vf[rv0]){int a=F(fi,0),b=F(fi,1),c2=F(fi,2);if(a==b||b==c2||a==c2)continue;new_vf.push_back(fi);}vf[rv0]=move(new_vf);vf[rv1].clear();
        unordered_set<int> neighbors;for(int fi:vf[rv0])for(int k=0;k<3;++k){int nb=F(fi,k);if(nb!=rv0&&alive[nb])neighbors.insert(nb);}
        for(int nb:neighbors){Collapse nc=edge_cost(rv0,nb);if(nc.cost<best_cost[rv0]||nc.cost<best_cost[nb]){best_cost[rv0]=min(best_cost[rv0],nc.cost);best_cost[nb]=min(best_cost[nb],nc.cost);heap.push(nc);}}
        current_v--;
        if(iter>100)break;
    }
    cerr<<"final current_v="<<current_v<<" heap empty="<<heap.empty()<<endl;
    save_obj();
    return 0;
}
