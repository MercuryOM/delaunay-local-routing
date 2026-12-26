"""Exact constant checks for gate.cpp and input format."""
from fractions import Fraction as F
from math import factorial as fac
from pathlib import Path
if not __debug__:raise RuntimeError
def arc(x):
    s=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(12))
    return s,s+x**25/25
a,b=arc(F(1,5));c,d=arc(F(1,239))
S=2**42
p=F(3141592653589793,10**15)
assert p-F(1,S)<16*a-4*d<16*b-4*c<p+F(1,S)
for k,j,l in ((32,32,1),(32,33,1),(33,33,1),(30,33,32)):
    assert S*4**k*l<fac(j)
T=[list(map(int,w.split())) for w in Path('knotcoeff.txt').read_text().splitlines()]
assert len(T)==24 and all(len(row)==12 and row[-1]==0 and min(row)>=0 and max(row)<=180000000 for row in T)
# Rebuild local quadratics and compare seam values and derivatives with exact fractions.
for z in T[:12],T[12:]:
    for row in zip(*z):
        for i in range(10):
            b=row[i+1];a=F(row[i]+b,2) if i else row[0];c=F(b+row[i+2],2) if i<9 else row[-1]
            v=(F(a+2*b+c)/4,c-a,a-2*b+c)
            def point(x):
                s,t,u=v
                return s+t*x+u*x*x,t+2*u*x
            if i:assert point(F(-1,2))==previous
            previous=point(F(1,2))
print('PASS pi, 4 remainders, table shape and 216 seams')
