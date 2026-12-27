"""Independent rational preprocessing for cells, initial data and Taylor polynomials."""
from fractions import Fraction as F
from math import comb,factorial as fac
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError("assertions required")
import re
S=1<<48
def atan(n):
    a=sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(36))
    return a,a+F(1,73*n**73)
a,b=atan(5);c,d=atan(239)
pl,ph=16*a-4*d,16*b-4*c


def enclose(l,h=None,m=S):
    if h==None:h=l
    return l*m//1,-(-h*m//1)
def coefficient(k,t):
    p=2*k
    return F((-1)**k,[fac(p),fac(p+1),fac(p+1)*(p+3)][t])

assert all(4*abs(coefficient(18,t))*16**18*S//2<1 for t in range(3))

out=(HERE/'grid.dat').open('w',encoding='ascii')
def emit(l,h=None):
    print(*enclose(l,h),file=out)
emit(pl,ph)
# [0,4], grid 1/32, degree 6, Taylor at closest grid point.
assert F(1,64)**7/fac(7)<F(1,S)
for i in range(129):
    t=F(i,32)
    power=[t**k for k in range(81)]
    for k in range(4): # cos,sinc,tau,sin
        for j in range(7):
            start=j+((j+(k==3))%2)
            def term(n):
                if k==3:v=F((-1)**((n-1)//2),fac(n))
                else:v=coefficient(n//2,k)
                return comb(n,j)*power[n-j]*v
            m=sum(term(n) for n in range(start,78,2))
            z=term(78+(k==3))
            emit(min(m,m+z),max(m,m+z))
# A(v) = sum_l P_l(y) * [1,h,h*h/v]_l, h=v-j, y=20*x/pi-i-1/2
raw=list(map(int,(HERE/(sys.argv[1] if len(sys.argv)>1 else 'table.dat')).read_text().split()))
assert len(raw)==1518 and min(raw)>=0 and not any(raw[22::23])
for level in range(3):
    def value(i,j):return F(raw[506*level+23*i+j],10**8)
    for i in range(20):
        def curve(j,z):
            a,b,c=[value(i+k,j) for k in range(3)]
            l=(a+b)/2 if i else a
            r=(b+c)/2 if i<19 else c
            return l+(2*(b-l)+(l-2*b+r)*z)*z
        def cell(j,z):
            g=[1+curve(t,z) for t in range(23)]
            k=(g[j+1]-g[j])/2
            if j==0:return g[0],k,F(0)
            p=sum((g[i]+g[i+1])/2 for i in range(j))/j
            d=(g[j]-p)/j
            return p,d,k-d
        for j in range(22):
            for a,b,c in zip(*(cell(j,z) for z in (0,F(1,2),1))):
                for v in (b,c-a,2*(a+c-2*b)): emit(v)
out.close()
print('independent center grid and surface coefficients generated')



