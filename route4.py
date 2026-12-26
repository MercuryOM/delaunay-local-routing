"""Floating-point implementation and tests of the proposed one-hop algorithm.
Points are complex numbers. Only 'next_hop' and the helpers it calls are the router.
"""
from math import asin,atan2,pi,sqrt
from cmath import phase
from pathlib import Path
V,M=2108,1000
S=[[int(v)/1.e8 for v in line.split()] for line in Path(__file__).with_name("bound.dat").read_text().splitlines()]
def price(S,m,x):
    z=10*x/pi
    i=min(9,int(z));u=z-i
    def slope(j):
        a,b,c=S[i][j],S[i+1][j],S[i+2][j]
        if i>0:a=(a+b)*.5
        if i<9:c=(b+c)*.5
        return a*(1-u)**2+2*b*u*(1-u)+c*u**2
    v=0.;prev=slope(0)
    for j in range(11):
        h=min(2/11,max(0.,m-2*j/11))
        if not h:break
        p=slope(j+1)
        v+=h*(prev+(p-prev)*h*11/4)
        prev=p
    return m+v
def cross(u,v):return (u.conjugate()*v).imag
def circle(u,v,w):
    a=v-u;b=w-u
    o=u+1j*(b*abs(a)**2-a*abs(b)**2)/(-2*cross(a,b))
    r=abs(o-u);d=sqrt(max(0.,r*r-o.imag**2));psi=asin(max(-1.,min(1.,o.imag/r)))
    def arc(v,side):
        angle=(side*(phase(v-o)+psi))%(2*pi)
        return angle/2
    def h(v,side,w):
        x=pi/2+side*psi
        m=arc(v,side)
        n=arc(w,-side)
        return 2*r*min(price(S[:12],m,x),price(S[12:24],m,x)+.1*n,price(S[24:],m,x)+.2*n)
    return (o.real-d,o.real+d,h)
def meet(a,b):
    return (b.imag*a.real-a.imag*b.real)/(b.imag-a.imag)
def rightmost(t,p,neighbors):
    W=sorted(neighbors,key=lambda q:phase(q-p));faces=[]
    for a,b in zip(W,W[1:]+W[:1]):
        if cross(a-p,b-p)<=0 or a.imag*b.imag>=0:continue
        if a.imag<0:a,b=b,a
        # A rightmost crossed incident triangle exits on the side opposite p.
        if cross(b-a,p-a)>=0:continue
        x=meet(a,b)
        if 0<x<t:faces.append((x,a,b))
    return max(faces,key=lambda f:f[0])[1:]
def next_hop(s,t,p,neighbors):
    if t in neighbors:return t
    v=(t-s)/abs(t-s)
    X={(q-s)/v:q for q in neighbors}
    P=(p-s)/v
    a,b=rightmost(abs(t-s),P,list(X))
    _,_,h=circle(P,a,b)
    return X[a] if abs(P-a)+h(a,1,b)<=abs(P-b)+h(b,-1,a) else X[b]
def stress():
    from scipy.spatial import Delaunay
    import numpy as np
    import json
    from pathlib import Path
    from itertools import combinations
    from collections import Counter
    rng=np.random.default_rng(815671)
    counts=Counter();max_ratio=0
    def trial(P,G,source,dest):
        nonlocal max_ratio
        s=P[source];t=P[dest];D=abs(t-s)
        n=len(P);Q={p:[P[j] for j in G[i]] for i,p in enumerate(P)}
        p=s;L=0.;seen=set()
        while p!=t:
            assert p not in seen;seen.add(p)
            w=next_hop(s,t,p,Q[p])
            assert w in Q[p]
            L+=abs(p-w);p=w
        assert L/D<=V/M+1.e-7
        max_ratio=max(max_ratio,L/D);counts['routes']+=1
        # Audit direct jumps between incident triangles, even when the router would choose otherwise.
        Y=[(q-s)/(t-s) for q in P]
        for i,p in enumerate(Y):
            if i in (source,dest) or dest in G[i]:continue
            if p.imag<0:Z=[x.conjugate() for x in Y];p=Z[i]
            else:Z=Y
            W=sorted([Z[j] for j in G[i]],key=lambda q:phase(q-p));enters=[];leaves=[]
            for a,b in zip(W,W[1:]+W[:1]):
                if cross(a-p,b-p)<=0:continue
                if a.imag>b.imag:a,b=b,a
                if a.imag>=0 or not 0<meet(p,a)<1:continue
                if b.imag<0:
                    if meet(p,a)<meet(p,b):a,b=b,a
                    enters.append((meet(p,a),a,b))
                elif cross(a-p,b-p)<0:enters.append((meet(p,a),a,b))
                else:leaves.append((meet(p,a),a,b))
            for x,l,b in enters:
                for y,u,a in leaves:
                    if x>y:continue
                    lo,ro,h=circle(p,l,b)
                    ln,rn,k=circle(p,u,a)
                    old=min(h(p,1,l),abs(p-l)+h(l,-1,p))
                    new=min(k(p,1,u),abs(p-u)+k(u,-1,p))
                    assert new-old<=(V/M)*(rn-ro)+1e-6
                    counts['same edge' if l==u else 'gap' if ln>=ro else 'overlap']+=1
    for j in range(320):
        A=rng.standard_normal((24,2))
        if j%3==0:A[:,1]*=.09
        if j%3==1:A/=np.linalg.norm(A,axis=1)[:,None]+rng.uniform(0,.001,(24,1))
        I,J=Delaunay(A).vertex_neighbor_vertices
        P=[complex(x,y) for x,y in A]
        G=[J[I[i]:I[i+1]] for i in range(len(P))]
        for _ in range(14):trial(P,G,*rng.choice(len(P),2,replace=False))
    print('random',counts,'max',max_ratio)
    import sys
    if len(sys.argv)>1:
        from proof import replay
        import proof
        replay(sys.argv[1])
        max_ratio=0.
        for i,(ids,g) in enumerate(zip(proof.A,proof.G)):
            S,T=(complex(*proof.P[id]) for id in ids[:2])
            p=ids[0];L=0.;seen=set()
            Z={x:complex(*proof.P[x]) for x in ids}
            while p!=ids[1]:
                assert p not in seen;seen.add(p)
                D={Z[y]:y for y in g[p]}
                q=next_hop(S,T,Z[p],D)
                L+=abs(Z[p]-q)
                p=D[q]
            if L/abs(S-T)>max_ratio:
                max_ratio=L/abs(S-T);witness=i
        print('family',len(proof.G),'max',max_ratio,'instance',witness)
if __name__=='__main__':stress()

