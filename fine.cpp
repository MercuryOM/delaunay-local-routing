// Three angular prices. Arithmetic from IndependentAudits-1226/H/domain.cpp. Run constants.py first.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
using namespace std;
using I=int64_t;using W=__int128_t;
constexpr int bits=47;
constexpr I S=I(1)<<bits, cap=I(1)<<62, V=2108*S/1000;
#define CHECK(p) do{if(!(p)){fprintf(stderr,"STOP at %d\n",__LINE__);abort();}}while(0)
struct R{
    I l,h;
    R():l(0),h(0){}
    R(I a,I b):l(a),h(b){CHECK(-cap<a&&a<=b&&b<cap);}
    I mid()const{return l+(h-l)/2;}
    I rad()const{return h-mid();}
};
R point(I x){return {x,x};}
R num(I x){CHECK(x>-32000&&x<32000);return point(x*S);}
R rational(I n,I d){
    CHECK(d>0);
    W x=W(n)*S;W a=x/d-(x%d<0),b=x/d+(x%d>0);CHECK(-cap<a&&b<cap);
    return {(I)a,(I)b};
}
R operator-(R a){return {-a.h,-a.l};}
R operator+(R a,R b){return {a.l+b.l,a.h+b.h};}
R operator-(R a,R b){return a+(-b);}
R wide(R a,I r){return a+R(-r,r);}
R join(R a,R b){return {min(a.l,b.l),max(a.h,b.h)};}
R operator*(R a,R b){
    W p=W(a.l)*b.l,q=W(a.h)*b.h,s=W(a.l)*b.h,t=W(a.h)*b.l;
    W lo=min(min(p,q),min(s,t))>>bits,hi=-((-max(max(p,q),max(s,t)))>>bits);
    CHECK(-cap<lo&&hi<cap);
    return {(I)lo,(I)hi};
}
R recip(R x){CHECK(x.l>0);return {rational(S,x.h).l,rational(S,x.l).h};}
double fp(I a){return ldexp(double(a),-bits);}
#include "constants.inc"
const R ONE=num(1),HALF=point(S/2),DX=PI*rational(1,10),DZ=recip(DX);
const R DV=rational(11,2),DM=rational(2,11);
struct Tr{R c,s,a,t;}; // cos, sin, sinc, tau
template<int n> Tr trig(R z){
    CHECK(z.l>=-4*S&&z.h<=4*S);
    I r=z.rad();
    R m=point(z.mid()),u=m*m*point(S/16);
    R c=co[17],a=si[17],t=ta[17];
    for(int j=16;j>=0;j--){
        if constexpr(n&1)c=c*u+co[j];
        if constexpr(n&6)a=a*u+si[j];
        if constexpr(n&8)t=t*u+ta[j];
    }
    Tr out;
    if constexpr(n&1)out.c=wide(c,1+r);
    if constexpr(n&2)out.s=wide(a*m,1+r);
    if constexpr(n&4)out.a=wide(a,1+(r+1)/2);
    if constexpr(n&8)out.t=wide(t,1+(r+3)/4);
    return out;
}
struct Poly{
    R a,b,c; // coefficients of 1,y,y^2, y=x/d-i-1/2
    R val(R y)const{
        R m=point(y.mid()),d=y-m;
        return a+(b+c*m)*m+(b+num(2)*c*m)*d+c*R(0,(d*d).h);
    }
    R diff(R y)const{return b+num(2)*c*y;}
};
Poly operator+(Poly p,Poly q){return {p.a+q.a,p.b+q.b,p.c+q.c};}
Poly operator-(Poly p,Poly q){return {p.a-q.a,p.b-q.b,p.c-q.c};}
Poly operator*(Poly p,R r){return {p.a*r,p.b*r,p.c*r};}
struct Bound{R a,am,ax;};
struct Cell{
    Poly b,k,l; // v=11 m/2, A=1+b+k v+l/v
    Bound get(R y,R v,int j)const{
        R vc=point(v.mid()),iv,dc;
        if(j){iv=recip(vc);R z=recip(v);dc=iv*iv-z*z;}
        Poly p=b+k*vc+l*iv, dp=k-l*(iv*iv);
        R dv=v-vc;
        R h=dp.val(y)+l.val(y)*dc;
        return {ONE+p.val(y)+h*dv,h*DV,(p.diff(y)+(dp.diff(y)+l.diff(y)*dc)*dv)*DZ};
    }
};
struct Surface{
    Cell c[10][11];
    void load(ifstream& in){
        I a[12][12];
        for(auto& r:a)for(auto& q:r){CHECK(in>>q);CHECK(q>=0&&q<=180000000);}
        for(auto& r:a)CHECK(!r[11]);
        for(int i=0;i<10;i++){
            Poly p[12];
            for(int j=0;j<12;j++){
                // exactly twice the three Bernstein values in units of 10^-8
                I l=i==0?2*a[0][j]:a[i][j]+a[i+1][j];
                I b=2*a[i+1][j];
                I r=i==9?2*a[11][j]:a[i+1][j]+a[i+2][j];
                p[j]={rational(l+2*b+r,800000000),rational(r-l,200000000),rational(l-2*b+r,200000000)};
            }
            Poly area;
            for(int j=0;j<11;j++){
                Poly k=(p[j+1]-p[j])*HALF;
                Poly b=p[j]-k*num(2*j);
                Poly l=area-(b+k*num(j))*num(j);
                c[i][j]={b,k,l};
                area=area+(p[j]+p[j+1])*HALF;
            }
        }
    }
    R opposite(int i,R y,R q)const{
        CHECK(q.l>=0&&q.h<=2*S);
        R v=q*DV,out;bool got=false;
        for(int j=0;j<11;j++){
            I a=max(v.l,j*S),b=min(v.h,(j+1)*S);
            if(a>b)continue;
            R w=c[9-i][j].get(-y,{a,b},j).a;
            out=got?join(out,w):w;got=true;
        }
        CHECK(got);return out;
    }
}F,G,H;
struct Stats{
    I nodes=0,leaves=0,away=0,safeF=0,safeH=0,safeG=0,none=0,ruledOut=0,leftF=0,leftG=0,directF=0;
    I best=0;int depth=0;
} results[110];
struct Box{
    int i,j;R y,v;
    Stats& st;
    R m,x,b;Tr tm,tx,td;
    Bound f,g,h;
    
    I maxD=0;
    bool leftG=false,leftF=false,direct=false;
    int which=0;
    bool branch(int side,bool& skip){
        which=side;
        if(skip)return true;
        auto [a,am,ax]=side==2?h:(side?g:f);
        R all[3]={f.a,g.a,h.a};
        I lo=0,hi=cap-1;
        for(int i=0;i<3;i++)if(side!=i){
            R d=(all[i]-a)*rational(10,abs(i-side));
            if(i<side)hi=min(hi,d.h);
            if(i>side)lo=max(lo,-d.h);
        }
        if(hi<=0||hi<lo||(m*point(lo)).l>b.h){skip=true;return true;}
        R inv=recip(tm.a);
        R C=am+ax+a*m*tm.t*inv;
        R E=(a*td.c-ax*td.s)*inv;
        R alpha=rational(side,10);
        // Dominance gap tested at the trial q=m w.
        auto lower=[&](I w,bool strict){
            R t=point(w),q=m*t;
            if(q.h>2*S||q.l<0)return false;
            if(side&&((m+q).h>=PI.l||(ONE+trig<1>(m+q).c-alpha).l<=0))return false;
            R h=q*HALF;
            R B=F.opposite(i,y,q)+trig<1>(m+h).c*trig<4>(h).a-alpha;
            R gap=a-tm.a-t*B;
            return strict?gap.l>0:gap.l>=0;
        };
        auto endpoint=[&](I w){
            if(w<S/12000||w>5*S)return false;
            R t=point(w),q=t*m;
            if(q.h>2*S)return false;
            auto h=trig<13>(q);
            if(h.a.l<=0)return false;
            R invq=recip(h.a);
            // Multiply inequality by w>0. Avoid dividing by a possibly small w.
            R z=tx.s*h.c*invq+q*tx.c;
            R p=E;
            if(side)p=p+alpha*(tx.s*(q+q*t*tm.c*inv*h.t*invq)-tx.c);
            R lhs=(p-point(V))*t+C*z;
            if(lhs.h>0)return false;
            // For diagnostics record a safe upper derivative for this test.
            I ub=V+rational(lhs.h,w).h;
            maxD=max(ub,maxD);
            return true;
        };
        I high=S;
        if(side){
            I u=hi;
            if(m.l>S/512)u=min(u,(b*recip(m)).h);
            if(u<=0||(u<=2*S&&lower(u,true))){skip=true;return true;}
            if(u<lo){skip=true;return true;}
            if(u>5*S||(m*(ONE+point(u))).h>=PI.l||!endpoint(u))return false;
            if(C.h<=0)return true;
            high=min(S,u);
        }else{
            if(E.h>V)return false;
            maxD=max(maxD,E.h);
            if(C.h<=0)return true;
            }
        if(lo>0&&endpoint(lo)){direct=true;return true;}
        // The following floating computation only proposes trial w. All accepting checks above use integers.
        double mm=fp(m.mid()),sm=fp(tx.s.h),cm=fp(tx.c.h),c=fp(C.h),slack=fp(V-E.h);
        double top=fp(high);
        if(!(mm>0&&c>0))return false;
        double w=atan2(mm*max(sm,0.0)*c,slack-mm*cm*c)/mm;
        if(side){
            double a0=0,a1=top;
            for(int step=0;step<23;step++){
                double trial=(a0+a1)/2,q=trial*mm;
                double p=c*mm*(sm/tan(q)+cm)+(0.1*side)*(sm*(q+(1-q/tan(q))/tan(mm))-fp(tx.c.l));
                if(p>slack)a0=trial;else a1=trial;
            }
            w=a1;
        }
        if(!isfinite(w)||w<0)return false;
        for(double k:{1.000002,1.00003,1.0004,1.003,1.02,1.15,1.7,3.0}){
            I z=min(high,max(S/11500,I(S*min(top,w*k))+1));
            if(endpoint(z)){
                if(!lower(z,false))return false;
                (side?leftG:leftF)=true;return true;
            }
            if(z==high)break;
        }
        return false;
    }
    bool ok(){
        m=v*DM;x=(num(i)+HALF+y)*DX;b=(num(9-i)+HALF-y)*DX;
        if(m.l>x.h){st.away++;return true;}
        tm=trig<13>(m);tx=trig<3>(x);td=trig<3>(x-m);
        if(tm.a.l<=0)return false;
        f=F.c[i][j].get(y,v,j);g=G.c[i][j].get(y,v,j);h=H.c[i][j].get(y,v,j);
        bool sf=false,sg=false,sh=false;
        if(b.l>=0&&b.h<=2*S){
            R cap=b*F.opposite(i,y,b)+td.s;
            sf|=(f.a*m).l>cap.h;sg|=(g.a*m).l>cap.h;sh|=(h.a*m).l>cap.h;
        }
        bool startG=sg;
        if(!branch(0,sf)||!branch(1,sg)||!branch(2,sh))return false;
        st.safeF+=!sf;st.safeG+=!sg;st.safeH+=!sh;st.none+=(sg&&sf&&sh);st.ruledOut+=sg&&!startG;
        st.leftF+=leftF;st.leftG+=leftG;st.directF+=direct;
        st.best=max(st.best,maxD);
        return true;
    }
};
void walk(int i,int j,R y,R v,int depth,Stats& t){
    ++t.nodes;t.depth=max(depth,t.depth);
    Box z{i,j,y,v,t};
    if(z.ok()){++t.leaves;return;}
    if(depth>=48){
        fprintf(stderr,"unresolved i=%d j=%d branch=%d y=%.15g v=%.15g\n",i,j,z.which,fp(y.mid()),fp(v.mid()));abort();
    }
    if(depth%2==0){
        I c=v.mid();walk(i,j,y,{v.l,c},depth+1,t);walk(i,j,y,{c,v.h},depth+1,t);
    }else{
        I c=y.mid();walk(i,j,{y.l,c},v,depth+1,t);walk(i,j,{c,y.h},v,depth+1,t);
    }
}
int main(int argc,char**argv){
    ifstream in(argc>1?argv[1]:"bound.dat");F.load(in);G.load(in);H.load(in);string extra;CHECK(!(in>>extra));
    R T=point(V);
    CHECK((T*T+ONE+num(2)*T*trig<1>(num(2)).c).h<4*S&&V>2*S);
    int init=0;I smallest=S;
    for(int i=0;i<5;i++)for(int a=0;a<512;a++){
        R y(a*(S/512)-S/2,(a+1)*(S/512)-S/2);
        R x=DX*(num(i)+HALF+y),p=x*DV;
        for(int j=0;j<11;j++){
            I l=max(p.l,j*S),h=min(p.h,(j+1)*S);
            if(l>h)continue;
            R val=F.c[i][j].get(y,{l,h},j).a;
            R slack=T*trig<4>(x).a-val;
            CHECK(slack.l>0);smallest=min(smallest,slack.l);init++;
        }
    }
    cout<<"scale "<<S<<" bound "<<V<<" initial "<<init<<" minimum normalized initial slack units "<<smallest<<endl;
    #pragma omp parallel for num_threads(3) schedule(dynamic)
    for(int id=0;id<110;id++){
        int j=id%11;
        walk(id/11,j,{-S/2,S/2},{j*S,(j+1)*S},0,results[id]);
    }
    cout<<"i j nodes leaves depth away none F G H strict_excl_G direct_F gap_F gap_G maxD_units\n";
    I count=0,nodes=0,mx=0,away=0,none=0,f=0,g=0,hh=0;int d=0;
    for(int id=0;id<110;id++){
        const auto &s=results[id];
        CHECK(s.nodes==2*s.leaves-1);
        count+=s.leaves;nodes+=s.nodes;mx=max(mx,s.best);d=max(d,s.depth);
        away+=s.away;none+=s.none;f+=s.safeF;g+=s.safeG;hh+=s.safeH;
        cout<<id/11<<" "<<id%11<<" "<<s.nodes<<" "<<s.leaves<<" "<<s.depth<<" "<<s.away<<" "<<s.none<<" "<<s.safeF<<" "<<s.safeG<<" "<<s.safeH<<" "<<s.ruledOut<<" "<<s.directF<<" "<<s.leftF<<" "<<s.leftG<<" "<<s.best<<"\n";
    }
    CHECK(nodes==2*count-110&&mx<=V&&g&&f);
    cout<<"PASS 110 cells nodes "<<nodes<<" leaves "<<count<<" maxDepth "<<d<<" outside "<<away<<" neither "<<none<<" F "<<f<<" G "<<g<<" H "<<hh<<" margin units "<<V-mx<<endl;
}


