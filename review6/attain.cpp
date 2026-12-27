// Optional finite upper bound. Use verified leaf stars. No hidden leaf id is used for replay.
#define EXTRA_TABLE
#include "audit.cpp"
#include <unordered_map>
#include <span>
struct Saved{
 vector<uint16_t> index,adj;
 span<const uint16_t> get(int x)const{
    return {adj.data()+index.at(x),size_t(index.at(x+1)-index.at(x))};
 }
};
Saved saveLeaf[leaf0];
void remember(int u,const Game& r){
 Saved& s=saveLeaf[u-leaf0];s.index.push_back(0);
 for(auto& v:r){
   for(auto e:v.edges)s.adj.push_back(uint16_t(e.to));
   assert(s.adj.size()<65535);s.index.push_back(uint16_t(s.adj.size()));
 }
}
using Key=vector<Z>;
struct Hash{
 size_t operator()(const Key& v)const{
   uint64_t a=17;
   for(auto x:v)a=(a^uint64_t(x))*0x9e3779b97f4a7c15ULL+(a>>25);
   return a;
 }
};
constexpr int hard=60480;
#include "ratios.inc"
void tryUpper(){competition();
 unordered_map<Key,int,Hash> table;
 table.reserve(2200000);
 Z A=records[1].values[0];assert(A==1139024031630848435LL);
 for(int mode:{0,1}){
    Z conflicts=0,totalHops=0,maxOther=0;
    int slow=0,longest=0;
    for(int iter=0;iter<leaf0;iter++){
       // During construction, start with the traced leaf. During replay use increasing order.
       int id=mode?iter:(iter==0?hard:iter==hard?0:iter);
       int u=id+leaf0;
       const Saved& t=saveLeaf[id];
       Points p;
       for(int l=dep;l>=0;l--){
          const auto& s=records[u>>l].extra;p.insert(p.end(),s.begin(),s.end());
       }
       assert(t.index.size()==p.size()+1);
       int x=0,hops=0,depth=0;
       Z paid=0;vector<bool> visited(p.size());
       while(x!=1){
          if(visited.at(x)){cerr<<"loop "<<mode<<" "<<id<<" "<<x<<endl;abort();}
          visited[x]=true;
          auto nbr=t.get(x);
          Key key;key.reserve(3+3*nbr.size());
          auto append=[&](int i){
             key.push_back(i);key.push_back(p.at(i).x);key.push_back(p.at(i).y);
          };
          append(x);for(int i:nbr)append(i);
          int y;
          if(!mode){
             int suggestion=-1;
             for(;;){
                auto& rec=records[u>>(dep-depth)];
                suggestion=rec.policy.at(x);
                if(suggestion>=0)break;
                ++depth;assert(depth<=dep);
             }
             auto [it,fresh]=table.try_emplace(move(key),suggestion);
             y=it->second;
             conflicts+=!fresh&&suggestion!=y;
          }else y=table.at(key);
          assert(find(nbr.begin(),nbr.end(),y)!=nbr.end());
          Z w=length(p[x],p[y]);
          assert(w<=A && paid<=A-w);
          paid+=w;
          ++hops;x=y;
       }
       totalHops+=hops;longest=max(longest,hops);
       if(id==hard){
          assert(paid==A&&hops==98);
          int u0=1,x0=0,steps=0;
          // The table was seeded exactly with the equality path. Recheck its entries.
          while(x0!=1){
             int y0=records[u0].policy.at(x0);
             if(y0<0){u0=2*u0-2-y0;continue;}
             Key k={x0,p[x0].x,p[x0].y};
             for(int i:t.get(x0))k.insert(k.end(),{i,p[i].x,p[i].y});
             assert(table.at(k)==y0);x0=y0;steps++;
          }
          assert(u0==u&&steps==hops);
       }else if(paid+hops>maxOther){maxOther=paid+hops;slow=id;}
    }
    cout<<(mode?"replay":"construct")<<" graphs "<<leaf0<<" hops "<<totalHops<<" longest "<<longest
        <<" table_size "<<table.size()<<" conflicts "<<conflicts<<" other_max "<<maxOther
        <<" leaf "<<slow<<" gap "<<A-maxOther<<endl;
    assert(maxOther<A-1);
 }
 cout<<"PASS finite memoryless table, normalized by common exact Q distance"<<endl;
}

