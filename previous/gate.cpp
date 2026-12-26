// C++17, GCC/Clang. All the inequalities use signed fixed-point intervals.
// Floating point is limited to choosing a positive trial w and diagnostic output.
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <cmath>
#include <limits>
#include <string>
using namespace std;
using Z=long long;
using W=__int128;
const Z S=1LL<<42;
const int N=12, I=N-2, J=N-1;
#define require(ok) do { if(!(ok)){cerr<<"rejected at "<<__LINE__<<endl;exit(2);} } while(false)
Z cast(W a){require(a<((W)1<<62) && a>-((W)1<<62));return (Z)a;}
Z down(W a,Z b){require(b>0);return cast(a/b-(a%b<0));}
struct A{
 Z l,h;
 A(int v=0):l(Z(v)*S),h(l){}
 A(Z a,Z b):l(a),h(b){require(a<=b);}
 double mid() const{return (.5/S)*(double(l)+double(h));}
};
A ratio(Z a,Z b){return {down(W(a)*S,b),-down(-W(a)*S,b)};}
A operator+(A a,A b){return {cast(W(a.l)+b.l),cast(W(a.h)+b.h)};}
A operator-(A a,A b){return {cast(W(a.l)-b.h),cast(W(a.h)-b.l)};}
A operator-(A a){return {-a.h,-a.l};}
A operator*(A a,A b){
 W x=W(a.l)*b.l,y=W(a.l)*b.h,z=W(a.h)*b.l,w=W(a.h)*b.h;
 return {down(min({x,y,z,w}),S),-down(-max({x,y,z,w}),S)};
}
A inv(A a){require(a.l>0);return {down(W(S)*S,a.h),-down(-W(S)*S,a.l)};}
A operator/(A a,A b){return a*inv(b);}
A hull(A a,A b){return {min(a.l,b.l),max(a.h,b.h)};}
A widen(A a,Z r){return a+A(-r,r);}
A center(A a){Z t=a.l+(a.h-a.l)/2;return {t,t};}
Z radius(A a){return (a.h-a.l+1)/2;}
A pi=ratio(3141592653589793LL,1000000000000000LL)+A(-1,1);
A H=ratio(2,J),X=pi/I;
A V;
struct Trig {A si,co,sc,tau;}; // sin,cos,sinc,(sinc-cos)/x^2
// Evaluate at the midpoint by Horner recurrence on normalized terms, not factorial coefficients.
Trig trig(A a){
    A b=center(a),z=b*b;
    require(-4*S<=a.l && a.h<=4*S);
    A sc=1,co=1,tau=ratio(1,3);
    // tau has coefficients 2(k+1)/(2k+3)!
    for(int k=14;k>=0;k--){
        sc=1-z*sc*ratio(1,(2*k+2)*(2*k+3));
        co=1-z*co*ratio(1,(2*k+1)*(2*k+2));
    }
    tau=ratio(1,3);
    for(int k=13;k>=0;k--)
        tau=ratio(1,3)-z*tau*ratio(k+2,(k+1)*(2*k+4)*(2*k+5));
    Z r=radius(a);
    return {widen(sc*b,r+2),widen(co,r+2),widen(sc,(r+1)/2+2),widen(tau,(r+3)/4+2)};
}
struct Poly{
 A c,d,e;
 A at(A u)const{return c+u*(d+e*u);}
 A diff(A u)const{return (d+2*e*u)/X;}
};
Poly make(A a,A b,A c){return {(a+2*b+c)/4,c-a,a-2*b+c};} // argument u relative to midcell
struct Info{A a,dx,dm;};
struct Table {
Poly Q[I][N],B[I][J],K[I][J],L[I][J];
void read(ifstream& in){
 A v[N][N];
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    Z z;require(bool(in>>z));require(z>=0 && z<=180000000 && (j<N-1 || !z));v[i][j]=ratio(z,100000000);
 }
 for(int i=0;i<I;i++){

    for(int j=0;j<N;j++){
        A P[]={i?(v[i][j]+v[i+1][j])/2:v[i][j],v[i+1][j],i==I-1?v[i+2][j]:(v[i+1][j]+v[i+2][j])/2};
        Q[i][j]=make(P[0],P[1],P[2]);
    }
    // On each m cell F/m = 1+B + Km + L/m.
    A aa[3]={0,0,0};
    for(int j=0;j<J;j++){
        Poly q=Q[i][j],w=Q[i][j+1];
        A a[]={q.c,q.d,q.e},b[]={w.c,w.d,w.e},u[3],v1[3],v2[3];
        for(int t=0;t<3;t++){
            v1[t]=(b[t]-a[t])/(2*H);
            u[t]=a[t]-2*v1[t]*(j*H);
            v2[t]=aa[t]-(j*H)*(u[t]+v1[t]*(j*H));
            aa[t]=aa[t]+H*(a[t]+b[t])/2;
        }
        B[i][j]={u[0],u[1],u[2]};K[i][j]={v1[0],v1[1],v1[2]};L[i][j]={v2[0],v2[1],v2[2]};
    }
 }
}
// Evaluate A=F/m and its x,m derivatives with centered bounds.
Info calc(int i,int j,A u,A m){
 auto b=B[i][j],k=K[i][j],l=L[i][j];
 A U=center(u),M=center(m);

 A A0=1+b.at(U)+k.at(U)*M;
 A DX0=b.diff(U)+k.diff(U)*M;
 A DM0=k.at(U);
 A DXX=2*(b.e+k.e*m)/(X*X),DXM=k.diff(u),DMM=0;
 if(j){
    A v=inv(m),v0=inv(M);


    A0=A0+l.at(U)*v0;
    DX0=DX0+l.diff(U)*v0;
    DM0=DM0-l.at(U)*v0*v0;
    DXX=DXX+2*l.e*v/(X*X);DXM=DXM-l.diff(u)*v*v;DMM=2*l.at(u)*v*v*v;
 }
 A du=(u-U)*X,dm=m-M;
 A outx=DX0+DXX*du+DXM*dm,outm=DM0+DXM*du+DMM*dm;
 return {A0+outx*du+outm*dm,outx,outm};
}
A other(int i,A u,A q){
    int a=max(0,int(q.l*J/(2*S))-1),b=min(J-1,int(q.h*J/(2*S))+1);
    bool seen=false;A h;
    for(int j=a;j<=b;j++){
        Z l=max(q.l,(H*j).l),r=min(q.h,(H*(j+1)).h);
        if(l>r)continue;
        A y=calc(I-1-i,j,-u,{l,r}).a;h=seen?hull(h,y):y;seen=true;
    }
    require(seen && q.l>=0 && q.h<=2*S);
    return h;
}
};
Table F,G; Z cnt[48],pass[6];
A rate=ratio(1,5);
int tag;
bool box(int i,int j,A u,A m){
 A x=X*(i+ratio(1,2)+u);
 if(m.l>x.h){pass[0]++;return true;}
 Info f=F.calc(i,j,u,m),g=G.calc(i,j,u,m);
 A tail=pi-x;
 auto T=trig(m),R=trig(x-m),Y=trig(x);
 if(T.sc.l<=0)return false;
 A w0=(f.a-g.a)/rate;
 bool skipf=(m*w0).l>tail.h,skipg=w0.h<=0;
 if(tail.l>=0 && tail.h<=2*S){
    A cap=tail*F.other(i,u,tail)+R.si;
    if((m*f.a-cap).l>0)skipf=true;
    if((m*g.a-cap).l>0)skipg=true;
 }
 if(skipf&&skipg){pass[1]++;return true;}
 for(int type=0;type<2;type++){
    if(type?skipg:skipf)continue;
    tag=type*10;
    Info a=type?g:f;
    A E=(a.a*R.co-a.dx*R.si)/T.sc;
    A C=a.dm+a.dx+a.a*m*T.tau/T.sc;
    A alpha=type?rate:0;
    auto valid=[&](A w,bool strict){
        A q=w*m;
        if(q.h>2*S||q.l<0)return false;
        if(type&&((m+q).h>=pi.l||(trig(m+q).co+1-rate).l<=0))return false;
        A gap=a.a-T.sc-w*(F.other(i,u,q)+trig(m+q/2).co*trig(q/2).sc-alpha);
        return strict?gap.l>0:gap.l>=0;
    };
    auto upper=[&](A w){
        if(w.l<S/100000||w.h>4*S||(m*w).h>2*S)return false;
        A q=w*m;auto W=trig(q);
        if(W.sc.l<=0)return false;
        A top=Y.si*W.co/(w*W.sc)+m*Y.co;
        A extra=alpha*(Y.si*(q+m*w*w*T.co/T.sc*W.tau/W.sc)-Y.co);
        return (E+C*top+extra).h<=V.l;
    };
    Z limit=S;
    if(type){
        Z U=w0.h;
        if(m.l>S/1024)U=min(U,(tail/m).h);
        if(U<=0)continue;
        if(U<2*S&&valid(A(U,U),true))continue;
        tag++;
        if(U>4*S||(m*(1+A(U,U))).h>=pi.l||!upper(A(U,U)))return false;
        if(C.h<=0)continue;
        limit=min(limit,U);
    }else{
        if(E.h>V.l)return false;
        if(C.h<=0)continue;
        if(w0.l>0&&upper(A(w0.l,w0.l)))continue;
    }
    tag+=3;
    // Estimate the first admissible left endpoint by finding the minimum of the
    // midpoint derivative. Only use this as a heuristic. Both tests below are rigorous.
    double l=0, r=double(limit)/S,sm=Y.si.mid(),mc=Y.co.mid(),mm=m.mid();
    double c=(double)C.h/S,slack=(V.l-E.h)/double(S),aa=alpha.mid();
    auto cot=[](double t){return abs(t)<1.e-5?1-t*t/3:t/tan(t);};
    if(type){
      double li=0,ri=r;
      for(int t=0;t<13;t++){
        double w=(li+ri)/2,q=mm*w;
        double deriv=aa*(sin(q)*sin(q)+(q-sin(q)*cos(q))*cot(mm)/mm);
        if(deriv<mm*c)li=w;else ri=w;
      }
      r=ri;
    }
    for(int t=0;t<29;t++){
        double w=(l+r)/2,q=mm*w;
        double val=c*(sm*cot(q)/w+mc*mm)+aa*(sm*(q+(1-cot(q))*cot(mm)/mm)-mc);
        if(val>slack)l=w;else r=w;
    }
    bool yes=false;
    for(double extra:{1.000015,1.00005,1.00013,1.0003,1.003,1.01,1.03,1.1,1.35,2.}){
        Z p=min(limit,max(S/90000,Z(S*r*extra)+2));
        A w(p,p);
        if(!upper(w))continue;
        if(valid(w,false)){yes=true;break;}
        break;
    }
    if(!yes)return false;
 }
 pass[3]++;return true;
}


void cover(int i,int j,A u,A m,int d){
 cnt[d]++;
 if(box(i,j,u,m))return;
 if(d>=44){
    cerr.precision(14);cerr<<"unresolved "<<i<<" "<<j<<" tag "<<tag<<" x "<<(X*(i+ratio(1,2)+u)).mid()<<" m "<<m.mid()<<endl;
    exit(3);
 }
 if(d%2==0){
    Z c=center(u).l;
    cover(i,j,{u.l,c},m,d+1);cover(i,j,{c,u.h},m,d+1);
 }else{
    Z c=center(m).l;
    cover(i,j,u,{m.l,c},d+1);cover(i,j,u,{c,m.h},d+1);
 }
}

void initial(){
    // Verify F(x,x) <= V sin x on 0 <= x <= pi/2, and exclude m>=2.
    require((1+V*V+2*V*trig(2).co).h<4*S);
    require(V.l>2*S && V.h<=3*S);
    int n=0;
    for(int i=0;i<I/2;i++)for(int h=0;h<256;h++){
       A u(-S/2+h*(S/256),-S/2+(h+1)*(S/256));
       A x=(u+i+ratio(1,2))*X;
       for(int j=0;j<J;j++){
          Z l=max(x.l,(H*j).l),r=min(x.h,(H*(j+1)).h);
          if(l>r)continue;
          A m(l,r);
          require((F.calc(i,j,u,m).a-V*trig(m).sc).h<0);
          n++;
       }
    }
    cout<<"initial checks "<<n<<endl;
}
int main(int argc,char**argv){
   ifstream in(argc>1?argv[1]:"coeff.txt"); F.read(in); G.read(in);
   V=ratio(argc>2?atoi(argv[2]):2130,1000);
   initial();
   for(int i=argc>3?atoi(argv[3]):0;i<(argc>4?atoi(argv[4]):I);i++){
       for(int j=0;j<J;j++)cover(i,j,{-S/2,S/2},{(j*H).l,((j+1)*H).h},0);
       cout<<"strip "<<i<<" leaves "<<pass[0]+pass[1]+pass[2]+pass[3]<<endl;
   }
   cout<<(argc>3?"PART ":"PASS ")<<V.mid()<<" counts ";
   for(auto x:pass)cout<<x<<" ";
   cout<<"depth histogram ";
   for(auto x:cnt)cout<<x<<" ";
   cout<<endl;
}






