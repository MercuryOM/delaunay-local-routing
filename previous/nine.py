"""Third-party-free, independent check of every path pair using Voronoi half-lines on each bisector."""
from itertools import combinations,permutations,product
from math import isqrt
from fractions import Fraction
if not __debug__:raise RuntimeError('enable assertions')
A=((-1869872,1),(100000000,0),(0,0),(13941706,13760604),(13941705,-13760605),
   (-13347663,22565742),(-13347664,-22565741),(-35279320,20533637),(69802898,-41869114))
B=(*A[:7],(-35279320,-20533637),(69802898,41869114))
U=1<<140
def dist2(x,y):return (x[0]-y[0])**2+(x[1]-y[1])**2
def solve(P):
    g=[set() for p in P];V=set(range(9))
    for i,j in combinations(V,2):
        # 2c=Pi+Pj+t*normal, with normal obtained by rotating Pj-Pi left.
        x,y=P[i];a,b=P[j];r,s=y-b,a-x
        down=[];up=[]
        for k in V-{i,j}:
            z,w=P[k]
            coeff=r*(z-x)+s*(w-y)
            rhs=(z-a)*(z-x)+(w-b)*(w-y)
            assert coeff
            (up if coeff>0 else down).append(Fraction(rhs,coeff))
        # Parallel constraints or equal cut locations witness collinearity or cocircularity.
        assert len(set(up+down))==7
        if not up or not down or max(down)<min(up):
            g[i].add(j);g[j].add(i)
    obs=[(P[i],tuple(sorted(P[j] for j in N))) for i,N in enumerate(g)]
    W=[]
    for k in range(8):
        for z in permutations(range(2,9),k):
            p=(0,*z,1)
            if any(j not in g[i] for i,j in zip(p,p[1:])):continue
            labels={obs[i]:P[j] for i,j in zip(p,p[1:])}
            roots=[dist2(P[i],P[j]) for i,j in zip(p,p[1:])]
            l=sum(isqrt(r*U**2) for r in roots)
            W.append((l,l+len(roots),p,labels))
    W.sort()
    assert W[0][1]<W[1][0]
    print('stars',list(map(sorted,g)),'simple',len(W),'shortest',W[0][2])
    return obs,W
a,wa=solve(A);b,wb=solve(B)
keys=set(a)&set(b);print('common keys at',sorted(A.index(k[0]) for k in keys))
assert a[0]!=b[0] and a[2]==b[2] and len(wa)==len(wb)==217
pairs=[(x,y) for x,y in product(wa,wb) if all(x[3][k]==y[3][k] for k in x[3].keys()&y[3].keys())]
def prove(title,choices,expect):
    hi,x,y=min((max(x[1],y[1]),x,y) for x,y in choices)
    assert x[1]<y[0] and y[2]==expect
    remain=[(a,b) for a,b in choices if max(a[0],b[0])<=hi]
    assert all(v[2]==expect for u,v in remain)
    L,H=y[:2];D=isqrt(dist2(A[0],A[1])*U**2)
    scale=10**9;lo=L*scale//(D+1)
    assert lo*(D+1)<L*scale<H*scale<(lo+1)*D
    print(title,'pairs',len(choices),'viable',len(remain),'one optimal pair',x[2],y[2],'strict bounds /10^9',lo,lo+1)
    return lo
assert prove('history',list(product(wa,wb)),(0,2,4,1))==1066166887
assert prove('stateless',pairs,(0,2,3,8,1))==1331265158
print('PASS')
