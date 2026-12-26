from math import factorial
from fractions import Fraction as R
from pathlib import Path
if not __debug__:raise RuntimeError('enable assertions')
S=2**47
def enc(a,b=None):
    if b is None:b=a
    return '{%d,%d}'%(a*S//1,-((-b*S)//1))
def atan(n):
    s=sum(R((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(48))
    return s,s+R(1,97*n**97)
l,u=atan(2);v,w=atan(3)
pi=enc(4*(l+v),4*(u+w))
lines=['const R PI='+pi+';']
# cos(z), sinc(z), tau(z) in powers of (z/4)^2.
for name,d,f in [('co',0,lambda k:1),('si',1,lambda k:1),('ta',3,lambda k:2*k+2)]:
    def coeff(k):return R((-16)**k*f(k),factorial(2*k+d))
    assert abs(coeff(18))*4*S<1 and abs(coeff(19))<abs(coeff(18))
    lines.append('const R '+name+'[18]={'+','.join(enc(coeff(k)) for k in range(18))+'};')
    print(name,'tail incl sin < 1/S, scaled bound',float(abs(coeff(18))*4*S))
print('pi enclosed',pi,'scale',S)
Path('constants.inc').write_text('\n'.join(lines)+'\n',encoding='ascii')
