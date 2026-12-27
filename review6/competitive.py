"""Pure integer proof for the small competitive family. Python standard library."""
from pathlib import Path
from heapq import heappush,heappop
from math import isqrt
from struct import iter_unpack
import sys
assert __debug__
file=sys.argv[1] if len(sys.argv)>1 else 'competition.bin'
depth=int(sys.argv[2]) if len(sys.argv)>2 else 11
data=open(file,'rb')
N=2**depth
M=4099*2**300
assert all(4099%i for i in range(2,65))
points={};graph={};baseline={}
def load(u,p):
    k=int.from_bytes(data.read(4),'little',signed=True)
    n=len(p)
    assert 0<k<1024-n
    raw=data.read(16*k);assert len(raw)==16*k
    a=p+[(M*x+i,M*y+i*i) for i,(x,y) in enumerate(iter_unpack('<qq',raw),n)]
    points[u]=a
    if u<N:
        load(2*u,a);load(2*u+1,a)
load(1,[]);assert not data.read(1) and len(points[1])>=2
def delta(a,b):return (a[0]-b[0],a[1]-b[1])
def det(v,w):return v[0]*w[1]-v[1]*w[0]
def dot(v,w):return v[0]*w[0]+v[1]*w[1]
def area(a,b,c):return det(delta(b,a),delta(c,a))
def dist2(a,b):
    d=delta(a,b);return dot(d,d)
def dt(p):
    n=len(p)
    # For an oriented edge ij with left and right faces ijk,jil, positive iff l is outside.
    def valid(i,j,k,l):
        v=delta(p[j],p[i]);z=delta(p[k],p[i]);w=delta(p[l],p[i])
        return dot(w,delta(p[l],p[j]))*det(v,z)-dot(z,delta(p[k],p[j]))*det(v,w)>0
    def side(i,j,k):return area(p[i],p[j],p[k])
    e={}
    def add(i,j,k):
        assert (i,j) not in e and side(i,j,k)>0
        if (j,i) in e and not valid(i,j,k,l:=e[j,i]):
            del e[j,i],e[i,l],e[l,j]
            add(i,l,k);add(l,j,k)
        else:
            assert (j,k) not in e and (k,i) not in e
            e[i,j]=k;e[j,k]=i;e[k,i]=j
    a=[];b=[]
    for i in sorted(range(n),key=p.__getitem__):
        while len(a)>1 and side(a[-2],a[-1],i)>0:add(a[-2],a.pop(),i)
        while len(b)>1 and side(b[-2],b[-1],i)<0:add(b.pop(),b[-1],i)
        a.append(i);b.append(i)
    # Check coverage and DT on the actual integers, independent of the route to the face list.
    h={};G=[{} for _ in p]
    for (i,j),k in e.items():
        assert side(i,j,k)>0 and e[j,k]==i and e[k,i]==j
        if (j,i) in e:
            assert valid(i,j,k,e[j,i])
        else:
            assert all(side(i,j,t)>0 for t in range(n) if t not in (i,j)) and i not in h
            h[i]=j
        G[i][j]=G[j][i]=isqrt(dist2(p[i],p[j]))
    assert len(e)==3*(2*n-2-len(h)) and len(h)>=3 and all(len(v)>=2 for v in G)
    j=i=next(iter(h))
    while h:j=h.pop(j)
    assert j==i
    return [dict(sorted(g.items())) for g in G]
def shortest(g):
    d={1:0};prev={};q=[(0,1)]
    while q:
        f,i=heappop(q)
        if d[i]!=f:continue
        for j,t in g[i].items():
            if j not in d or f+t<d[j]:
                d[j]=f+t;prev[j]=i;heappush(q,(f+t,j))
    assert len(d)==len(g)
    assert all(d[i]<=d[j]+w for i,v in enumerate(g) for j,w in v.items())
    path=[0];slack=[]
    while (i:=path[-1])!=1:
        j=prev[i];assert d[i]==d[j]+g[i][j]
        slack.extend(w+d[v]-d[i] for v,w in g[i].items() if v!=j)
        path.append(j)
    assert min(slack)>len(path)
    return d[0],path
for u in range(2*N-1,0,-1):
    p=points[u];n=len(p)
    if u>=N:
        g=dt(p);baseline[u]=shortest(g)
    else:
        g=[a if a==b and max(a,default=n)<n else {} for a,b in zip(graph[2*u][:n],graph[2*u+1][:n])]
    graph[u]=g
sizes=[len(points[u]) for u in range(N,2*N)];print('graphs',N,'size range',min(sizes),max(sizes),'sites',sum(sizes))
def solve(a,b):
    # confirmed stars use all edges, unknown stars permit immediate commitment
    D={};move={}
    for u in range(2*N-1,0,-1):
        g=graph[u];n=len(g)
        d=[None]*n;act=[None]*n;q=[]
        for i,v in enumerate(g):
            if i!=1 and v:continue
            if u>=N:
                assert i==1
                d[i]=-a*baseline[u][0]
            else:
                t=max([2*u,2*u+1],key=lambda t:D[t][i])
                d[i]=D[t][i];act[i]=-t
            heappush(q,(d[i],i))
        inbound=[[] for _ in g]
        for i,v in enumerate(g):
            if i!=1:
                for j,t in v.items():inbound[j].append((i,t))
        while q:
            f,j=heappop(q)
            if d[j]!=f:continue
            for i,w in inbound[j]:
                if d[i] is None or d[i]>f+b*w:
                    d[i]=f+b*w;act[i]=j;heappush(q,(d[i],i))
        for i,v in enumerate(g):
            assert d[i]!=None
            if i!=1:
                for j,w in v.items():assert d[i]<=d[j]+b*w
        D[u]=d;move[u]=act
    path=[0];u=1;L=0;gap=[]
    while u<N or path[-1]!=1:
        x=path[-1];y=move[u][x]
        if y<0:
            assert y in [-2*u,-2*u-1] and D[u][x]==D[-y][x];u=-y;continue
        v=graph[u][x];assert D[u][x]==D[u][y]+b*v[y]
        L+=v[y];gap.extend(b*w+D[u][j]-D[u][x] for j,w in v.items() if j!=y)
        path.append(y)
    assert D[1][0]==L*b-a*baseline[u][0]
    return D[1][0],move,u,path,L,min(gap)
a,b=29,20
for k in range(30):
    F,move,hard,path,L,gap=solve(a,b)
    print('step',k,'threshold',a/b,'hard',hard-N,'response',L/baseline[hard][0])
    if F==0:break
    a,b=L,baseline[hard][0]
assert F==0 and a==L and b==baseline[hard][0]
# If the witness path is followed, its true ratio is at most (a+h)/b.
# Every deviating path pays at least a/b * floor-offline + gap/b.
h=len(path)-1
assert all(gap>h*f+(a+h)*(len(w)-1) for f,w in baseline.values())
print('critical world',hard-N,'online',path,'offline',baseline[hard][1])
print('online hops',len(path)-1,'offline hops',len(baseline[hard][1])-1,'integer costs',a,b)
print('first deviation slack / denominator',gap/b)
K=10**32;r=a*K//b
assert a*K>r*(b+len(baseline[hard][1])) and (a+h)*K<(r+1)*b
print('PASS strict global competitive lower',r,'/',K)

# The following is an existence search. Every accepted table must replay on all input stars.
import random
def try_table(order,boost):
    table={};conflicts=0
    for rep in (0,1):
        counts=0
        for u in (order if not rep else range(N,2*N)):
            p=points[u];g=graph[u];v=1;walk=[0];w=0
            while (x:=walk[-1])!=1:
                key=(p[x],tuple(sorted(p[j] for j in g[x])))
                if not rep:
                    while move[v][x]<0:v=u>>(depth-v.bit_length())
                    if key in table and table[key]!=p[move[v][x]]:conflicts+=1
                    if key not in table:
                        y=move[v][x]
                        if boost and y in walk:
                            js=[j for j in g[x] if j not in walk]
                            if not js:return False
                            y=min(js,key=lambda j:dist2(p[j],p[1]))
                        table[key]=p[y]
                y=p.index(table[key])
                if y in walk:
                    if rep:raise AssertionError('replay cycle')
                    if verbose:print('cycle',u-N,x,y,v,walk[-9:])
                    return False
                assert y in g[x]
                w+=g[x][y];walk.append(y);counts+=1
            if u==hard:assert walk==path
            elif (w+len(walk))* (b+len(baseline[hard][1]))>=a*baseline[u][0]:
                if rep:raise AssertionError('replay cost')
                if verbose:print('over',u-N,w/baseline[u][0])
                return False
        print('build' if not rep else 'replay',len(table),'keys',counts,'hops',conflicts,'construction conflicts')
    return True
order=[j for j in range(N,2*N) if j!=hard]
rng=random.Random(91)
for i in range(65):
    verbose=i<4
    if i==1:order.reverse()
    if i>=2:rng.shuffle(order)
    if try_table([hard]+order,i!=0):
        print('PASS exact finite optimum both information models, order',i)
        break
else:raise AssertionError('Table not established. Lower bound only.')

