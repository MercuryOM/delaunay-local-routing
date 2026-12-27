"""Check one actual leaf, using unscaled Q and no triangulation routine.
The continuation labels in trace.txt are certified by independent.cpp, NOT by this file.
"""
from pathlib import Path
from math import isqrt
from struct import unpack_from, iter_unpack
assert __debug__
B = 2**59
M = 4099 * 2**300
A = 1139024031630848435
den = B+3
def frozen_leaf(number):
    raw = Path('family.bin').read_bytes()
    def visit(start, lo, hi):
        size, = unpack_from('<i', raw, start)
        start += 4
        end = start + size * 16
        if lo <= number < hi:
            yield from iter_unpack('<qq',raw[start:end])
        if hi-lo > 1:
            mid = (lo+hi)//2
            end = yield from visit(end, lo, mid)
            end = yield from visit(end, mid, hi)
        return end
    return list(visit(0,0,2**18))
def sq(points,i,j):
    a,b = points[i]
    x,y = points[j]
    return (a-x)**2+(b-y)**2
def star(points,i):
    # For each possible neighbor j, seek a center on its perpendicular bisector.
    a,b = points[i]
    vec = [(x-a,y-b) for x,y in points]
    # Choosing the nearest constraints first is an optimization only.
    constraints = sorted(((x*x+y*y,x,y) for x,y in vec if x or y))
    for j,(x,y) in enumerate(vec):
        if j == i: continue
        lo,ld,hi,hd = -1,0,1,0  # -infinity, +infinity
        for L,u,v in constraints:
            if (x,y)==(u,v):continue
            d = x*v-y*u
            assert d
            w = L-u*x-v*y
            if d>0 and w*hd < hi*d:
                hi,hd = w,d
            if d<0 and (-w)*ld > lo*(-d):
                lo,ld = -w,-d
            if ld and hd and lo*hd >= hi*ld:
                assert lo*hd != hi*ld
                break
        else:
            yield j
def dec(x,n):
    digits = str(x).zfill(n+1)
    return digits[:-n]+'.'+digits[-n:]
def main():
    lines = iter(Path('trace.txt').read_text().splitlines())
    number,n = map(int,next(lines).split())
    P = [tuple(map(int, next(lines).split())) for _ in range(n)]
    assert P == frozen_leaf(number) and P[:2]==[(0,0),(B+1,1)]
    Q = [(M*x+i,M*y+i*i) for i,(x,y) in enumerate(P)]
    path, deficits, paid, u, c, rad = [0], [], 0, 1, 0, []
    for line in lines:
        node,x,y,dx,*row = map(int,line.split())
        assert node==u and x==path[-1]!=1 and paid+dx==A
        if y<0:
            side=-2-y
            assert len(row)==2 and side in (0,1) and row[side]==max(row)==dx
            u=u*2+side
            c+=1
            continue
        assert len(row)%3==0
        assert list(star(Q,x))==row[::3] and y in row[::3]
        for z,w,dz in zip(row[::3],row[1::3],row[2::3]):
            assert w==isqrt(sq(P,x,z)) and w>0
            assert sq(Q,x,z)*2**480 >= (M*w*(2**240-1))**2
            if z==y:
                assert w+dz==dx
                paid+=w
                rad.append(sq(Q,x,z))
                path.append(z)
            else:
                assert w+dz>dx
                deficits.append((w+dz-dx,node,x,z))
    assert u==2**18+number and paid==A and path[-1]==1
    N=10**60
    t=sq(Q,0,1)
    total=sum(isqrt(r*N*N) for r in rad)
    k=len(rad)
    assert (M*B)**2<t<((B+2)*M)**2
    gap=min(deficits)[0]
    # Any single deviation forces at least (A+gap)*(1-2^-240)*M.
    assert N*M*(2**240-1)*(A+gap) > 2**240*(total+k)
    # Strict radical interval by squaring, normalized by the EXACT endpoint distance.
    F=10**48
    h=isqrt((total*F)**2//(N*N*t))
    assert h*h*N*N*t < (total*F)**2 < ((total+k)*F)**2 < (h+1)**2*N*N*t
    assert A*10**9>1975800000*(B+3) and h*(B+3)>A*F
    print('actual Q leaf',number,'n',n,'commits',c,'hops',k,'all candidate neighbors',k*(n-1))
    print('path',' '.join(map(str,path)))
    print('deviations',len(deficits),'minimum (slack, node, x, z)',min(deficits))
    print('A',paid,'strict decimal margin',A*10**9-1975800000*(B+3))
    print('radical normalized', dec(h,48),'< R <',dec(h+1,48))
    print('PASS exact star and first-deviation checks conditional on the certified continuation labels')
if __name__=='__main__':main()

