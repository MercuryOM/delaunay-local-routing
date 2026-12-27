// Exact integer gap game. Reuse only already checked adjacency and leaf distances.
// A fee in an edge is floor(length) at the reference coordinates.
// U is certified by a decreasing path in a verified leaf, allowing one unit per hop.
constexpr Z scale=1000000000;
struct PairCost{Z online,offline;};
using List=vector<PairCost>;
Wide margin(PairCost a,Z k){return Wide(scale)*a.online-Wide(k)*a.offline;}
List gapGame(int u,int first,int size,Points& p,Z k){
 auto& rec=records[u];auto old=p.size();p.insert(p.end(),rec.extra.begin(),rec.extra.end());
 int n=p.size();assert(n==int(rec.values.size()));
 if(size==1){
    assert(u==leaf0+first);
    Z U=rec.values[0]+n;
    assert(B<=U&&U<=4*B);
    List out;out.reserve(n);
    for(Z x:rec.values)out.push_back({x,U});
    p.resize(old);return out;
 }
 List a=gapGame(2*u,first,size/2,p,k),b=gapGame(2*u+1,first+size/2,size/2,p,k);
 a.resize(n);auto& s=saveLeaf[first];
 Game gr(n);
 for(int x=0;x<n;x++){
    if(x==1 || rec.policy[x]<0){
        assert(x==1||rec.policy[x]==-2||rec.policy[x]==-3);
        if(margin(a[x],k)<margin(b[x],k))a[x]=b[x];
    }else{
        a[x]={cap,0};
        for(int y:s.get(x)){
            assert(y<n);
            gr[x].edges.push_back({y,length(p[x],p[y])});
        }
    }
 }
 bool changed=true;
 for(int i=0;changed;i++){
    assert(i<=n);changed=false;
    for(int j=0;j<n;j++){
        int x=(i%2)?j:n-1-j;
        for(auto [y,f]:gr[x].edges){
            if(a[y].offline==0)continue;
            if(margin(a[x],k)>margin(a[y],k)+Wide(scale)*f){
                a[x]={a[y].online+f,a[y].offline};changed=true;
            }
        }
    }
 }
 for(int x=0;x<n;x++){
    assert(a[x].offline>0&&a[x].online>=0);
    for(auto [y,f]:gr[x].edges)assert(margin(a[x],k)<=margin(a[y],k)+Wide(scale)*f);
 }
 p.resize(old);return a;
}
void competition(){
 Z k=1350000000,proven=0;
 for(int i=0;i<8;i++){
    Points p;
    auto a=gapGame(1,0,leaf0,p,k)[0];
    auto g=margin(a,k);
    cout<<"competition k "<<k<<" online "<<a.online<<" U "<<a.offline<<" signed margin / scale "<<(long double)g/scale<<endl;
    if(g>scale)proven=max(k,proven);
    Z next=(Wide(scale)*a.online-2*scale)/a.offline;
    if(next==k)break;
    assert(next>0&&next<3000000000LL);
    k=next;
 }
 assert(proven>0);
 cout<<"PASS strict competitive lower bound "<<proven<<"/"<<scale<<endl;
}
