// Standalone audit. Input: the binary point tree ONLY. Use C++20, GMP, OpenMP.
// Build triangles by inserting sites in file order, including faces at infinity.
// All floating decisions are proposals only. Reject unless the resulting list,
// hull supports, Voronoi bisector intervals, stars and all values certify exactly.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>
#include <gmp.h>
#include <omp.h>
#ifdef NDEBUG
#error do not turn off checks
#endif
using namespace std;
using Z=int64_t;
using Wide=__int128_t;
constexpr Z B=Z(1)<<59, cap=6*B;
constexpr int dep=18, leaf0=1<<dep;
struct Pt{Z x,y; Pt operator-(Pt b)const{return {x-b.x,y-b.y};}};
static_assert(sizeof(Pt)==16 && endian::native==endian::little);
Wide dot(Pt a,Pt b){return Wide(a.x)*b.x+Wide(a.y)*b.y;}
Wide area(Pt a,Pt b){return Wide(a.x)*b.y-Wide(a.y)*b.x;}
using Points=vector<Pt>;
struct Big{
 mpz_t a,b,c,d;
 Big(){mpz_inits(a,b,c,d,nullptr);}
 ~Big(){mpz_clears(a,b,c,d,nullptr);}
 void put(mpz_t x,Wide t){
   Wide m=t<0?-t:t; mpz_import(x,1,1,16,0,0,&m);if(t<0)mpz_neg(x,x);
 }
 int cmp(Wide u,Wide v,Wide w,Wide z){
   put(a,u);put(b,v);put(c,w);put(d,z);
   mpz_mul(a,a,b);mpz_mul(c,c,d);return mpz_cmp(a,c);
 }
};
thread_local Big big;
int cmpDisk(Pt p,Pt q,Pt r,Pt s){
 // sign negative iff s is strictly OUTSIDE the oriented CCW circle p,q,r.
 return big.cmp(dot(r-p,r-q), area(q-p,s-p),dot(s-p,s-q),area(q-p,r-p));
}
Z length(Pt a,Pt b){
 Wide r=dot(a-b,a-b);assert(r>0);
 Z k=Z(sqrtl((long double)r));
 while(Wide(k)*k>r)--k;
 while(Wide(k+1)*(k+1)<=r)++k;
 assert(k>0 && Wide(k)*k<=r && Wide(k+1)*(k+1)>r);
 return k;
}
struct Face{
 int a,b,c;
 double ux=0,uy=0,vx=0,vy=0,us=0,vs=0,cr=0;
 Face(int i,int j,int k,const Points& p):a(i),b(j),c(k){
   if(a<0){a=j;b=k;c=i;}else if(b<0){a=k;b=i;c=j;}
   assert(a>=0&&b>=0);
   if(c<0)return;
   Pt u=p[b]-p[a],v=p[c]-p[a]; assert(area(u,v)>0);
   ux=u.x;uy=u.y;vx=v.x;vy=v.y;
   us=double(dot(u,u));vs=double(dot(v,v));cr=double(area(u,v));
 }
 bool removeAt(const Points& p,int t)const{
   Pt w=p[t]-p[a];
   if(c<0)return area(p[b]-p[a],w)>0;
   double x=w.x,y=w.y;
   double f=cr*(x*x+y*y)-us*(x*vy-y*vx)-vs*(ux*y-uy*x);
   double est=cr*(x*x+y*y)+us*(abs(x*vy)+abs(y*vx))+vs*(abs(ux*y)+abs(uy*x));
   if(abs(f)>1e-12*est)return f<0;
   return cmpDisk(p[a],p[b],p[c],p[t])>0;
 }
};
using Mesh=vector<Face>;
using Pair=pair<int,int>;
void insertPoint(Mesh& m,const Points& p,int t){
 if(t<2)return;
 if(t==2){
   int i=0,j=1;if(area(p[1]-p[0],p[2]-p[0])<0)swap(i,j);
   m.emplace_back(i,j,t,p);m.emplace_back(j,i,-1,p);
   m.emplace_back(t,j,-1,p);m.emplace_back(i,t,-1,p);return;
 }
 vector<Pair> rim;rim.reserve(20);
 auto toggle=[&](int i,int j){
   auto f=find(rim.begin(),rim.end(),Pair{j,i});
   if(f==rim.end())rim.emplace_back(i,j);
   else {*f=rim.back();rim.pop_back();}
 };
 for(size_t i=0;i<m.size();){
   const Face& f=m[i];
   if(!f.removeAt(p,t)){++i;continue;}
   toggle(f.a,f.b);toggle(f.b,f.c);toggle(f.c,f.a);
   m[i]=m.back();m.pop_back();
 }
 assert(rim.size()>=3);
 for(auto [i,j]:rim)m.emplace_back(i,j,t,p);
 assert(int(m.size())==2*(t+1)-2);
}
struct Count{
 Z leaves=0,sites=0,tri=0,interior=0,hull=0,supports=0,known=0,unresolved=0,moves=0,capHits=0;
 int minSites=1024,maxSites=0,maxDegree=0;
};
Count tally[64];
struct Edge{int to; Z fee; bool operator==(const Edge&)const=default;};
struct Cell{vector<Edge> edges; Z d=cap;};
using Game=vector<Cell>;
#ifdef EXTRA_TABLE
void remember(int u,const Game& r);
void tryUpper();
#endif
struct Side{int i,j,k; int id()const{return min(i,j)*1024+max(i,j);}};
Game verify(const Points& p,const Mesh& m,Count& cnt){
 int n=int(p.size());Game rows(n);
 ++cnt.leaves;cnt.sites+=n;cnt.minSites=min(cnt.minSites,n);cnt.maxSites=max(cnt.maxSites,n);
 vector<Side> sides;sides.reserve(6*n);
 for(auto &f:m)if(f.c>=0){
    int a=f.a,b=f.b,c=f.c;
    assert(min({a,b,c})>=0&&max({a,b,c})<n);
    assert(area(p[b]-p[a],p[c]-p[a])>0);
    sides.push_back({a,b,c});sides.push_back({b,c,a});sides.push_back({c,a,b});
 }
 sort(sides.begin(),sides.end(),[](Side s,Side t){return s.id()<t.id();});
 vector<int> next(n,-1);
 int h=0,origin=-1;
 for(size_t pos=0;pos<sides.size();){
    Side r=sides[pos++];auto [i,j,k]=r;
    if(pos<sides.size()&&r.id()==sides[pos].id()){
       Side s=sides[pos++];assert(i==s.j&&j==s.i);
       assert(pos==sides.size()||sides[pos].id()!=r.id());
       assert(cmpDisk(p[i],p[j],p[k],p[s.k])<0);++cnt.interior;
    }else{
       // Exact supporting half-planes against every other site; no hull algorithm trusted.
       for(int l=0;l<n;l++)if(l!=i&&l!=j)assert(area(p[j]-p[i],p[l]-p[i])>0);
       cnt.supports+=n-2;assert(next[i]<0);next[i]=j;origin=i;++h;
    }
    Z w=length(p[i],p[j]);rows[i].edges.push_back({j,w});rows[j].edges.push_back({i,w});
 }
 assert(h>=3&&int(sides.size())==3*(2*n-h-2));
 int x=origin;for(int j=0;j<h;j++){assert(x>=0);int y=next[x];next[x]=-1;x=y;}
 assert(x==origin);
 for(auto &r:rows){
    assert(r.edges.size()>=2);cnt.maxDegree=max(cnt.maxDegree,int(r.edges.size()));
    for(size_t j=1;j<r.edges.size();j++)assert(r.edges[j-1].to<r.edges[j].to);
 }
 cnt.tri+=sides.size()/3;cnt.hull+=h;
 return rows;
}
struct Record{Points extra;vector<Z> values;vector<short> policy;};
Record records[2*leaf0];
Z entries=0;
void parse(ifstream& input,int u,int base){
 int32_t m;input.read((char*)&m,4);assert(input&&m>0&&m<1024-base);
 Points &p=records[u].extra;p.resize(m);input.read((char*)p.data(),m*16);assert(input);
 for(auto z:p)assert(-3*B<z.x&&z.x<3*B&&-3*B<z.y&&z.y<3*B);
 if(u==1)assert(m>=3&&p[0].x==0&&p[0].y==0&&p[1].x==B+1&&p[1].y==1);
 entries+=m;
 if(u<leaf0){parse(input,2*u,base+m);parse(input,2*u+1,base+m);}
}
void extend(int u,Points& p,Mesh& m){
 for(auto z:records[u].extra){p.push_back(z);insertPoint(m,p,int(p.size())-1);}
}
// Label correction by scanning the outgoing arcs of each row. No reversed edge assumption.
void prices(int u,Game& g,Count& c){
 auto& log=records[u];int n=int(g.size());
 log.values.resize(n);log.policy.resize(n,-1);
 g[1].d=0;
 bool changed=true;
 for(int pass=0;changed;pass++){
    assert(pass<=n);changed=false;
    for(int j=0;j<n;j++){
       int i=(pass%2?j:n-1-j);
       if(i==1)continue;
       auto& r=g[i];
       for(auto e:r.edges)if(g[e.to].d+e.fee<r.d){r.d=g[e.to].d+e.fee;changed=true;}
    }
 }
 for(int i=0;i<n;i++){
   auto& row=g[i];log.values[i]=row.d;assert(0<=row.d&&row.d<=cap);
   c.capHits+=(row.d==cap);
   if(row.edges.empty()){
      ++c.unresolved;assert(u<leaf0);
      Z l=records[2*u].values.at(i),r=records[2*u+1].values.at(i);
      assert(row.d==max(l,r));log.policy[i]=l>=r?-2:-3;
   }else{
      ++c.known;
      for(auto e:row.edges){
         assert(e.to>=0&&e.to<n);
         Z bound=e.fee+g[e.to].d;
         assert(row.d<=bound);
         if(i!=1)++c.moves;
         if(row.d==bound&&log.policy[i]==-1)log.policy[i]=short(e.to);
      }
      assert(i==1||log.policy[i]>=0||row.d==cap);
   }
 }
 assert(log.values[1]==0);
}
Game join(int u,int n,Game& a,const Game& b){
 assert(int(a.size())>n&&int(b.size())>n);
 a.resize(n);
 for(int i=0;i<n;i++){
    Cell &v=a[i];
    bool certain=!v.edges.empty()&&v.edges==b[i].edges;
    for(auto e:v.edges)if(e.to>=n)certain=false;
    if(certain)v.d=cap;
    else {v.edges.clear();v.d=max(v.d,b[i].d);}
 }
 prices(u,a,tally[omp_get_thread_num()]);return move(a);
}
Game subtree(int u,Points p,Mesh m){
 extend(u,p,m);
 if(u>=leaf0){
   auto& cnt=tally[omp_get_thread_num()];
   Game r=verify(p,m,cnt);
#ifdef EXTRA_TABLE
   remember(u,r);
#endif
   prices(u,r,cnt);return r;
 }
 Game l=subtree(2*u,p,m),r=subtree(2*u+1,p,m);
 return join(u,int(p.size()),l,r);
}
Game frontier[64];
Game top(int u,int size){
 if(u>=32)return move(frontier[u]);
 size+=int(records[u].extra.size());
 Game a=top(u*2,size),b=top(u*2+1,size);
 return join(u,size,a,b);
}
void witness(const Game& root){
 int u=1,x=0,steps=0,commits=0;
 vector<array<int,3>> path;
 while(x!=1){
   assert(++steps<20000);
   int y=records[u].policy.at(x);path.push_back({u,x,y});
   if(y<0){assert(u<leaf0&&y<=-2);u=2*u+(-2-y);commits++;}
   else x=y;
 }
 while(u<leaf0)u*=2;
 Points p;Mesh m;
 for(int l=dep;l>=0;--l)extend(u>>l,p,m);
 Count aux;Game one=verify(p,m,aux);
 ofstream out("trace.txt");assert(out);out<<u-leaf0<<" "<<p.size()<<"\n";
 for(auto z:p)out<<z.x<<" "<<z.y<<"\n";
 Z paid=0,delta=INT64_MAX;int alternatives=0;
 for(auto [v,i,j]:path){
    auto& d=records[v].values;
    assert(paid+d.at(i)==root[0].d);
    out<<v<<" "<<i<<" "<<j<<" "<<d[i];
    if(j<0){
       out<<" "<<records[v*2].values[i]<<" "<<records[v*2+1].values[i];
    }else{
       Z pay=0;
       for(auto e:one[i].edges){
          Z diff=d.at(e.to)+e.fee-d[i];assert(diff>=0);
          out<<" "<<e.to<<" "<<e.fee<<" "<<d[e.to];
          if(e.to!=j){++alternatives;delta=min(delta,diff);}
          else {assert(diff==0);pay=e.fee;}
       }
       assert(pay>0);paid+=pay;
    }
    out<<"\n";
 }
 out.close();assert(out&&paid==root[0].d);
 cout<<"leaf "<<u-leaf0<<" commitments "<<commits<<" hops "<<steps-commits
     <<" alternatives "<<alternatives<<" min_gap "<<delta<<" sum "<<paid<<"\n";
}
int main(int argc,char** argv){
 assert(argc==2&&omp_get_max_threads()<=64);
 double start=omp_get_wtime();
 for(int j=2;j*j<=4099;++j)assert(4099%j!=0);
 ifstream f(argv[1],ios::binary);parse(f,1,0);assert(f.peek()==EOF&&f.eof());
 cout<<"prefix_entries "<<entries<<" threads "<<omp_get_max_threads()<<endl;
 #pragma omp parallel for schedule(dynamic,1)
 for(int q=32;q<64;q++){
    Points p;Mesh m;for(int shift=5;shift>=1;shift--)extend(q>>shift,p,m);
    frontier[q]=subtree(q,p,m);
    #pragma omp critical
    cerr<<"block "<<q<<" elapsed "<<omp_get_wtime()-start<<endl;
 }
 Game r=top(1,0);Count a;
 for(auto c:tally){
   a.leaves+=c.leaves;a.sites+=c.sites;a.tri+=c.tri;a.interior+=c.interior;a.hull+=c.hull;
   a.supports+=c.supports;a.known+=c.known;a.unresolved+=c.unresolved;a.moves+=c.moves;a.capHits+=c.capHits;
   a.minSites=min(a.minSites,c.minSites);a.maxSites=max(a.maxSites,c.maxSites);a.maxDegree=max(a.maxDegree,c.maxDegree);
 }
 assert(a.leaves==leaf0&&a.capHits==0);
 cout<<"graphs "<<a.leaves<<" sites "<<a.sites<<" range "<<a.minSites<<" "<<a.maxSites<<" max_degree "<<a.maxDegree<<"\n";
 cout<<"faces "<<a.tri<<" interior "<<a.interior<<" hull "<<a.hull<<" support_tests "<<a.supports<<"\n";
 cout<<"confirmed "<<a.known<<" unconfirmed "<<a.unresolved<<" choices "<<a.moves<<" capped "<<a.capHits<<"\n";
 cout<<"root "<<r[0].d<<" degree "<<r[0].edges.size()<<" neighbors";
 for(auto e:r[0].edges)cout<<" "<<e.to;
 cout<<endl;
 witness(r);
 assert(Wide(r[0].d)*1000000000>Wide(1975800000)*(B+3));
 cout<<"PASS elapsed "<<omp_get_wtime()-start<<endl;
#ifdef EXTRA_TABLE
 tryUpper();
#endif
}
