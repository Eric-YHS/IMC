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

using namespace std;

using MeshV = Eigen::Matrix<double, Eigen::Dynamic, 3, Eigen::RowMajor>;
using MeshF = Eigen::Matrix<int,    Eigen::Dynamic, 3, Eigen::RowMajor>;

static MeshV V;
static MeshF F;

struct Quadric {
    double a, b, c, d, e, f, g, h, i, j;
    Quadric() : a(0),b(0),c(0),d(0),e(0),f(0),g(0),h(0),i(0),j(0) {}
    Quadric(double n[4]) {
        a = n[0]*n[0]; b = n[0]*n[1]; c = n[0]*n[2]; d = n[0]*n[3];
        e = n[1]*n[1]; f = n[1]*n[2]; g = n[1]*n[3];
        h = n[2]*n[2]; i = n[2]*n[3];
        j = n[3]*n[3];
    }
    Quadric operator+(const Quadric& o) const { Quadric r; r.a=a+o.a; r.b=b+o.b; r.c=c+o.c; r.d=d+o.d; r.e=e+o.e; r.f=f+o.f; r.g=g+o.g; r.h=h+o.h; r.i=i+o.i; r.j=j+o.j; return r; }
    Quadric& operator+=(const Quadric& o) { a+=o.a; b+=o.b; c+=o.c; d+=o.d; e+=o.e; f+=o.f; g+=o.g; h+=o.h; i+=o.i; j+=o.j; return *this; }
    double eval(double x, double y, double z) const {
        return a*x*x + 2*b*x*y + 2*c*x*z + 2*d*x + e*y*y + 2*f*y*z + 2*g*y + h*z*z + 2*i*z + j;
    }
};

struct Edge { int v0, v1; Edge(int a,int b):v0(min(a,b)),v1(max(a,b)){} bool operator==(const Edge& o) const { return v0==o.v0 && v1==o.v1; } };
struct EdgeHash { size_t operator()(const Edge& e) const { return ((size_t)e.v0 << 32) ^ (size_t)e.v1; } };

static vector<char> slurp_stdin() { vector<char> buf; buf.reserve(1<<27); char chunk[1<<16]; size_t n; while((n=fread(chunk,1,sizeof(chunk),stdin))>0) buf.insert(buf.end(), chunk, chunk+n); buf.push_back('\0'); return buf; }
static void load_obj() { auto buf=slurp_stdin(); char* p=buf.data(); long nv=strtol(p,&p,10), nf=strtol(p,&p,10); V.resize(nv,3); F.resize(nf,3); for(long i=0;i<nv;++i){while(*p==' '||*p=='\n'||*p=='\r'||*p=='\t')++p; ++p; V(i,0)=strtod(p,&p);V(i,1)=strtod(p,&p);V(i,2)=strtod(p,&p);} for(long i=0;i<nf;++i){while(*p==' '||*p=='\n'||*p=='\r'||*p=='\t')++p; ++p; F(i,0)=(int)strtol(p,&p,10)-1;F(i,1)=(int)strtol(p,&p,10)-1;F(i,2)=(int)strtol(p,&p,10)-1;} }

int main() {
    load_obj();
    long orig_v=V.rows(), orig_f=F.rows();
    cerr << "orig_v=" << orig_v << " orig_f=" << orig_f << endl;
    vector<vector<int>> vf(orig_v);
    for(int i=0;i<orig_f;++i){vf[F(i,0)].push_back(i);vf[F(i,1)].push_back(i);vf[F(i,2)].push_back(i);}
    unordered_map<Edge, vector<int>, EdgeHash> edge_faces;
    for(int fi=0; fi<orig_f; ++fi) for(int k=0;k<3;++k){int a=F(fi,k), b=F(fi,(k+1)%3); edge_faces[Edge(a,b)].push_back(fi);}
    cerr << "edges=" << edge_faces.size() << endl;
    vector<Quadric> quadrics(orig_v);
    for(int fi=0; fi<orig_f; ++fi){
        Eigen::RowVector3d a=V.row(F(fi,0)), b=V.row(F(fi,1)), c=V.row(F(fi,2));
        Eigen::RowVector3d n=(b-a).cross(c-a); double area=n.norm(); if(area<1e-15) continue; n/=area;
        double d_plane=-n.dot(a); double plane[4]={n.x(),n.y(),n.z(),d_plane}; Quadric q(plane);
        double w=area*0.5; q.a*=w;q.b*=w;q.c*=w;q.d*=w;q.e*=w;q.f*=w;q.g*=w;q.h*=w;q.i*=w;q.j*=w;
        quadrics[F(fi,0)]+=q; quadrics[F(fi,1)]+=q; quadrics[F(fi,2)]+=q;
    }
    struct Collapse { double cost; int v0,v1; Eigen::RowVector3d target; bool operator<(const Collapse& o) const { return cost > o.cost; } };
    vector<double> best_cost(orig_v, 1e100);
    priority_queue<Collapse> heap;
    unordered_set<Edge, EdgeHash> seen;
    for(int fi=0; fi<orig_f; ++fi) for(int k=0;k<3;++k){int a=F(fi,k), b=F(fi,(k+1)%3); Edge e(a,b); if(seen.count(e)) continue; seen.insert(e);
        Collapse c; c.v0=a;c.v1=b; Quadric Q=quadrics[a]+quadrics[b];
        Eigen::Matrix3d A; A<<Q.a,Q.b,Q.c,Q.b,Q.e,Q.f,Q.c,Q.f,Q.h; Eigen::Vector3d b_vec(-Q.d,-Q.g,-Q.i);
        Eigen::FullPivLU<Eigen::Matrix3d> lu(A);
        if(lu.isInvertible()){Eigen::Vector3d opt=lu.solve(b_vec); c.target=opt; c.cost=Q.eval(opt.x(),opt.y(),opt.z());} else {
            Eigen::RowVector3d mp=(V.row(a)+V.row(b))*0.5; double cm=Q.eval(mp.x(),mp.y(),mp.z()); double ca=Q.eval(V(a,0),V(a,1),V(a,2)); double cb=Q.eval(V(b,0),V(b,1),V(b,2));
            if(cm<=ca&&cm<=cb){c.target=mp;c.cost=cm;} else if(ca<=cb){c.target=V.row(a);c.cost=ca;} else {c.target=V.row(b);c.cost=cb;}
        }
        if(c.cost<0)c.cost=0;
        cerr << "edge " << a << "-" << b << " cost=" << c.cost << " push=" << (c.cost < best_cost[a] || c.cost < best_cost[b]) << endl;
        if(c.cost < best_cost[a] || c.cost < best_cost[b]){ best_cost[a]=min(best_cost[a],c.cost); best_cost[b]=min(best_cost[b],c.cost); heap.push(c); }
    }
    cerr << "heap size=" << heap.size() << endl;
    return 0;
}
