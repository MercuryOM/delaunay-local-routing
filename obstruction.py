"""Integer interval proof for the price-template obstruction. No external packages."""
from pathlib import Path
from math import factorial,isqrt,asin
from fractions import Fraction as F
if not __debug__:raise RuntimeError
S=10**65
class I:
    __slots__='l','h'
    def __init__(self,l,h=None):
        self.l=l;self.h=l if h is None else h
        assert self.l<=self.h
    def __neg__(a):return I(-a.h,-a.l)
    def __add__(a,b):return I(a.l+b.l,a.h+b.h)
    def __sub__(a,b):return I(a.l-b.h,a.h-b.l)
    def __mul__(a,b):
        u=a.l*b.l,a.h*b.l,a.l*b.h,a.h*b.h
        return I(min(u)//S,-(-max(u)//S))
    def __truediv__(a,b):
        assert b.l>0
        return a*I(S*S//b.h,-(-S*S//b.l))
    def pos(a):return a.l>0
    def sqrt(a):
        assert a.l>0
        return I(isqrt(S*a.l),1+isqrt(S*a.h))
    def mid(a):return (a.l+a.h)/(2*S)
def rat(a,b=1):
    q=F(a)/b
    return I(q*S//1,-(-q*S//1))
def atan(n):
    q=sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(54))
    return I(q*S//1,-(-(q+F(1,109*n**109))*S//1))
pi=rat(16)*atan(5)-rat(4)*atan(239)
one=I(S);zero=I(0);half=rat(1,2);two=rat(2);hp=pi*half
# Rational Taylor coefficients, evaluated as normalized Horner steps.
deg=60
assert (8**122)*S<factorial(122) and (8**123)*S<factorial(123)
inv=[rat(1,(2*j)*(2*j-1)) for j in range(1,deg+1)][::-1]
isc=[rat(1,(2*j)*(2*j+1)) for j in range(1,deg+1)][::-1]
def trig(a):
    assert -8*S<=a.l<=a.h<=8*S
    b=a*a;u=v=one
    for c,d in zip(inv,isc):
        u=one-(b*u)*c
        v=one-(b*v)*d
    return a*v+I(-1,1),u+I(-1,1)
def phi(y,r):
    # Floating guess, accepted solely by the strict interval checks below.
    x=round(asin(y.mid()/r.mid())*10**14)
    a=rat(x-100,10**14);b=rat(x+100,10**14)
    assert (a+hp).pos() and (hp-b).pos()
    assert (y-r*trig(a)[0]).pos() and (r*trig(b)[0]-y).pos()
    return I(a.l,b.h)
def verify(name,depth,target):
    raw=Path(name).read_text(encoding='utf-8-sig').split()
    it=iter(raw);next(it) # placeholder for pi/2
    a=rat(next(it));assert a.pos() and (pi-a).pos()
    results=[]
    def visit(path,L,x,y,r,g,u,sign):
        d=rat(next(it));c=rat(next(it));s=rat(sign)
        g=g+s*d*half;u=u-d*half
        assert d.pos() and (hp+g).pos() and (hp-g).pos()
        assert u.pos() and (c-u).pos() and (pi-c).pos()
        assert (y+r*trig(g+u)[0]).pos() and (-y-r*trig(g-u)[0]).pos()
        su,cu=trig(u);sc,cc=trig(c);sg,cg=trig(g)
        h=r*su;R=h/sc;e=r*cu-R*cc
        assert e.pos()
        x=x+e*cg;y=y+e*sg
        if len(path)==depth:
            f=phi(y,R)
            b=s*(g+f)
            assert (c+b).pos() and (c-b).pos()
            T=x+(R*R-y*y).sqrt()
            l=L+R*(c+b);z=L+two*h+R*(c-b)
            assert (l-T*target).pos() and (z-T*target).pos()
            results.append((min((l/T).l,(z/T).l),path,T))
            return
        w=rat(next(it))
        g=g-s*w*half;u=c-w*half
        assert w.pos() and u.pos() and (hp+g).pos() and (hp-g).pos()
        assert (y+R*trig(g+u)[0]).pos() and (-y-R*trig(g-u)[0]).pos()
        visit(path+'0',L+R*w,x,y,R,g,u,sign)
        visit(path+'1',L+two*h,x,y,R,g,u,-sign)
    visit('',a,one,zero,one,zero,pi-a,1)
    assert next(it,None) is None and len(results)==2**depth
    lo,which,_=min(results)
    print(name,'scalars',len(raw),'leaves',len(results),'terminal tests',2*len(results))
    print('minimum certified ratio in units 1e-16',lo//(S//10**16),'leaf',which)
    print('different right roots (display only)',min(t.mid() for _,_,t in results),max(t.mid() for _,_,t in results))
    assert min(t.h for _,_,t in results)<max(t.l for _,_,t in results)
    print('PASS',target.l,'/',S)
if __name__=='__main__':verify('h12.txt',12,rat(196869,100000))
