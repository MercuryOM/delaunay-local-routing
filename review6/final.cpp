#include <omp.h>
// Adapted from Round5/enclose.cpp. Integer intervals, transformed local vertical Taylor form,
// separate 1/32 lookup grid, closed quadtree and trial positive left bounds.
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <cassert>
#include <cstdint>
#include <iostream>
using namespace std;
#ifdef NDEBUG
#error need assertions
#endif
using L=int64_t;using W=__int128;
constexpr int N=48;constexpr L S=L(1)<<N,limit=L(1)<<62;
L V=296674625453031LL*2;
struct I{
    L l,h;
    I():l(0),h(0){}
    explicit I(L a):l(a),h(a){assert(-limit<a&&a<limit);}
    I(L a,L b):l(a),h(b){assert(-limit<a&&a<=b&&b<limit);}
    L mid()const{return (l+h)/2;}
    L rad()const{return (h-l+1)/2;}
};
const I one(S),two(2*S),half(S/2),dv(11*S);
I operator+(I a,I b){return I(a.l+b.l,a.h+b.h);}
I operator-(I a,I b){return I(a.l-b.h,a.h-b.l);}
I operator-(I a){return I(-a.h,-a.l);}
I operator*(I a,I b){
    W A=W(a.l)*b.l,B=W(a.l)*b.h,C=W(a.h)*b.l,D=W(a.h)*b.h;
    W l=min({A,B,C,D})>>N,r=(max({A,B,C,D})+S-1)>>N;
    assert(l>-limit&&r<limit);return I(L(l),L(r));
}
I inv(I a){
    assert(a.l>0);constexpr W n=W(S)*S;
    W q=(n+a.l-1)/a.l;assert(q<limit);
    return I(L(n/a.h),L(q));
}
I around(I v,L d){assert(d>=0);return v+I(-d,d);}
I pi,dx,fac,dm,al[3],tab[129][4][7];
I fn(int k,I a){
    assert(-4*S<=a.l&&a.h<=4*S);
    L mid=abs(a.mid()),i=(mid+S/64)/(S/32);
    I u(mid-i*(S/32));const I* p=tab[i][k];
    I v=p[6];for(int j=6;j;--j)v=p[j-1]+v*u;
    if(k==3&&a.mid()<0)v=-v;
    L r=a.rad(),d=k==1?2:k==2?4:1;
    return around(v,1+(r+d-1)/d);
}
I cs(I a){return fn(0,a);}I sc(I a){return fn(1,a);}I tau(I a){return fn(2,a);}I sn(I a){return fn(3,a);}
struct Quad{
    I c,d,e;
    Quad plus(Quad q,I t)const{return {c+q.c*t,d+q.d*t,e+q.e*t};}
    I der(I y)const{return d+two*e*y;}
    I eval(I y)const{
        I z(y.mid());
        return c+z*(d+z*e)+der(y)*(y-z);
    }
};
struct Jet{I a,m,x;};
struct Piece{
    Quad p,d,r;
    Jet run(int j,I v,I y)const{
        if(!j)return {p.eval(y)+d.eval(y)*v,d.eval(y)*dv,(p.der(y)+d.der(y)*v)*fac};
        I center(v.mid()),h=center-I(j*S),s=h*inv(center);
        Quad b=p.plus(d,h).plus(r,s*h),g=d.plus(r,s*(two-s));
        // change in u(v)=1-j^2/v^2 from center. Evaluate as a difference.
        I a=I(j*S)*inv(v),t=one-s,change=t*t-a*a;
        I m=g.eval(y)+r.eval(y)*change;
        I ax=b.der(y)+(g.der(y)+r.der(y)*change)*(v-center);
        return {b.eval(y)+m*(v-center),m*dv,ax*fac};
    }
} price[3][20][22];
I opposite(int i,I y,I n){
    assert(n.l>=0&&n.h<=2*S);I v=n*dv;
    int st=int(v.l/S),ed=int(v.h/S);st=min(21,st);ed=min(21,ed);
    L lo=limit,hi=-limit;
    for(int k=st;k<=ed;k++){
        I z(max(v.l,k*S),min(v.h,(k+1)*S));
        I b=price[0][19-i][k].run(k,z,-y).a;
        lo=min(lo,b.l);hi=max(hi,b.h);
    }
    return I(lo,hi);
}
void init(){
    ifstream in("grid.dat");
    auto read=[&](){L a,b;in>>a>>b;assert(in);return I(a,b);};
    pi=read();dx=pi*inv(I(20*S));fac=inv(dx);dm=inv(dv);
    al[1]=inv(I(10*S));al[2]=inv(I(5*S));
    for(auto &r:tab)for(auto&f:r)for(auto&x:f)x=read();
    for(auto &r:price)for(auto&t:r)for(auto &p:t)
        for(auto q:{&p.p,&p.d,&p.r}) *q={read(),read(),read()};
    string s;assert(!(in>>s));
    assert(V>2*S&&(I(V)*I(V)+one+two*I(V)*cs(two)).h<4*S);
    int cnt=0;L slack=S;
    for(int k=0;k<10;k++)for(int j=0;j<2048;++j){
        I y(j*(S/2048)-S/2,(j+1)*(S/2048)-S/2);
        I x=(I(k*S)+half+y)*dx,v=x*dv;
        for(int a=0;a<22;++a){
            L l=max(a*S,v.l),h=min((a+1)*S,v.h);if(l>h)continue;
            I q=price[0][k][a].run(a,I(l,h),y).a;
            L delta=(I(V)*sc(x)-q).l;
            assert(delta>0);slack=min(slack,delta);++cnt;
        }
    }
    cout<<"target "<<V<<"/"<<S<<" initial "<<cnt<<" minimum slack "<<slack<<endl;
}
struct Count{L roots=0,nodes=0,leaves=0,away=0,test[3]={},right[3]={},left[3]={},trial[3]={};int depth=0;};
struct Test{
    int i,j;I y,v;Count& stats;
    bool run(){
        I x=(I(i*S)+half+y)*dx,m=v*dm,b=(I((19-i)*S)+half-y)*dx;
        if(m.l>x.h){++stats.away;return true;}
        I sm=sc(m),cm=cs(m),im=inv(sm),tm=tau(m),sx=sn(x),cx=cs(x),sd=sn(x-m),cd=cs(x-m);
        Jet f[3];for(int l=0;l<3;l++)f[l]=price[l][i][j].run(j,v,y);
        I upper(32*S);if(b.h<=2*S)upper=b*opposite(i,y,b)+sd;
        for(int k:{2,1,0}){
            auto [a,am,ax]=f[k];if((m*a).l>upper.h)continue;
            I e=(cd*a-sd*ax)*im,c=am+ax+a*m*tm*im,alfa=al[k];
            L low=0,high=limit-1;
            for(int l=0;l<3;l++)if(l!=k){
                // (k-l) w <= 10(A_l-A_k)
                if(l>k)low=max(low,((a-f[l].a)*I((10/(l-k))*S)).l);
                else high=min(high,((f[l].a-a)*I((10/(k-l))*S)).h);
            }
            if(k&&m.l>=S/512)high=min(high,(b*inv(m)).h);
            if(high<low||high<=0||(I(low)*m).l>b.h)continue;
            auto gap=[&](L w,bool strict){
                I t(w),q=m*t;
                if(q.h>2*S)return false;
                if(k&&((m+q).h>=pi.l||(one+cs(m+q)-alfa).l<=0))return false;
                I z=a-sm-t*(opposite(i,y,q)-alfa+sc(half*q)*cs(m+half*q));
                return strict?z.l>0:z.l>=0;
            };
            auto ok=[&](L w){
                if(w<=0||w>6*S)return false;
                I t(w),q=m*t;
                if(q.h>2*S)return false;
                I iq=inv(sc(q));
                // w sin(x+n) / (sin n/m) after cancellation, via angle sum
                I z=sx*cs(q)*iq+q*cx;
                I g=e-I(V);
                if(k)g=g+alfa*(sx*q*(one+t*cm*im*tau(q)*iq)-cx);
                return (c*z+t*g).h<=0;
            };
            if(k&&high<=2*S&&gap(high,true))continue;
            ++stats.test[k];
            if(k){
                if(high>6*S||(m*(one+I(high))).h>=pi.l||!ok(high))return false;
            }else if(e.h>V)return false;
            ++stats.right[k];
            if(c.h<=0)continue;
            if(low>0&&ok(low)){++stats.left[k];continue;}
            // A search heuristic only. Validate the actual fixed point endpoint separately.
            auto fp=[](L a){return ldexp(double(a),-N);};
            double M=fp(m.mid()),Y=fp(sx.h),Z=fp(cx.h),C=fp(c.h),H=fp(V-e.h);
            L cap=min(high,S);
            if(M<=0||C<=0)return false;
            double w=atan2(max(0.,Y)*M*C,H-M*C*Z)/M;
            if(k){
                double a0=0,a1=fp(cap),ct=1/tan(M);
                for(int iter=0;iter<22;iter++){
                    double t=(a0+a1)/2,q=t*M,cq=1/tan(q);
                    double lhs=M*C*(Y*cq+Z)+k*.1*(Y*(q+ct*(1-q*cq))-fp(cx.l));
                    if(lhs>H)a0=t;else a1=t;
                }
                w=a1;
            }
            if(!isfinite(w)||w<0)return false;
            bool found=false;
            for(double amp:{1.000001,1.00002,1.0003,1.002,1.015,1.10,1.55,2.5,5.0}){
                L u=max(L(1),L(S*min(fp(cap),amp*w)));
                if(ok(u)){
                    if(!gap(u,false))return false;
                    found=true;break;
                }
                if(u==cap)break;
            }
            if(!found)return false;
            ++stats.trial[k];
        }
        return true;
    }
};
void tree(int i,int j,I y,I v,int d,Count &s){
    s.depth=max(s.depth,d);++s.nodes;
    Test t{i,j,y,v,s};
    if(t.run()){++s.leaves;return;}
    if(d>=25){
        fprintf(stderr,"unresolved i=%d j=%d y=%.13g v=%.13g\n",i,j,double(y.mid())/S,double(v.mid())/S);abort();
    }
    for(auto a:{I(y.l,y.mid()),I(y.mid(),y.h)})for(auto b:{I(v.l,v.mid()),I(v.mid(),v.h)})
        tree(i,j,a,b,d+1,s);
}
int main(int argc,char**argv){
    assert(argc==2);V=stoll(argv[1]);assert(V>2*S&&V<3*S);
    init();
    // 440 cells, extra initial strips to balance the workload
    constexpr int n=440*16;static Count stat[n];
    #pragma omp parallel for num_threads(6) schedule(dynamic,1)
    for(int id=0;id<n;++id){
        int k=id/16,i=19-k/22,j=k%22,r=id%16;
        L l=-S/2+(r%4)*(S/4),h=j*S+(r/4)*(S/4);
        tree(i,j,I(l,l+S/4),I(h,h+S/4),0,stat[id]); if(id%352==351) { fprintf(stderr,"scheduled x strip %d, t=%g\n",i,omp_get_wtime()); fflush(stderr); }
    }
    Count all;
    for(auto &s:stat){
        assert(3*s.nodes+1==4*s.leaves);
        all.roots++;all.nodes+=s.nodes;all.leaves+=s.leaves;all.away+=s.away;
        for(int k=0;k<3;k++){
            all.test[k]+=s.test[k];all.right[k]+=s.right[k];
            all.left[k]+=s.left[k];all.trial[k]+=s.trial[k];
        }
        all.depth=max(s.depth,all.depth);
    }
    cout<<"layer tests (including parent attempts), successful right, direct left, trial left\n";
    for(int k=0;k<3;k++)cout<<k<<" "<<all.test[k]<<" "<<all.right[k]<<" "<<all.left[k]<<" "<<all.trial[k]<<endl;
    cout<<"PASS "<<all.roots<<" roots "<<all.nodes<<" nodes "<<all.leaves<<" leaves "<<all.away<<" outside "<<all.depth<<" max depth"<<endl;
}


