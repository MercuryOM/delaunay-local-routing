"""Integer reconstruction and finite game for the fixed 2,048 queries."""
import json
from pathlib import Path
from collections import deque,defaultdict
from math import isqrt
from functools import cache
if not __debug__: raise RuntimeError("enable asserts")
M=2000003
assert all(M%i for i in range(2,isqrt(M)+1))
def turn(a,b,c):
    x,y=P[a]; u,v=P[b]; w,z=P[c]
    return (u-x)*(z-y)-(v-y)*(w-x)
def dot(a,b,c):
    x,y=P[a]; u,v=P[b]; w,z=P[c]
    return (x-w)*(u-w)+(y-z)*(v-z)
def build(ids):
    assert len(set(ids))==len(set(P[i][0]%M for i in ids))==len(ids)
    assert all(type(x) is type(y) is int and 4*(x%M)<M and (y-x*x)%M==0 for x,y in map(P.__getitem__,ids))
    H={}; work=[]
    def tri(a,b,c):
        assert turn(a,b,c)>0
        for u,v,w in ((a,b,c),(b,c,a),(c,a,b)):
            assert (u,v) not in H
            H[u,v]=w
            work.append((u,v))
    # Add points lexicographically, joining to the visible hull chain.
    for sign in (1,-1):
        st=[]
        for k in sorted(ids):
            while len(st)>=2 and sign*turn(st[-2],st[-1],k)<0:
                j=st.pop(); i=st[-1]
                if sign==1:tri(i,k,j)
                else:tri(i,j,k)
            st.append(k)
    def legal(a,b,c,d):
        z=dot(a,b,c)*turn(b,a,d)+dot(a,b,d)*turn(a,b,c)
        assert z
        return z>0
    flips=0
    while work:
        a,b=work.pop()
        if (a,b) not in H or (b,a) not in H:continue
        c=H[a,b]; d=H[b,a]
        if not legal(a,b,c,d):
            for e in ((a,b),(b,c),(c,a),(b,a),(a,d),(d,b)):del H[e]
            tri(c,d,b);tri(d,c,a);flips+=1
    adj={i:set() for i in ids};faces=set()
    for (a,b),c in H.items():
        if (b,a) in H:assert legal(a,b,c,H[b,a])
        adj[a].add(b);adj[b].add(a)
        if a==min(a,b,c): faces.add((a,b,c))
    assert len(faces)*3==len(H)
    return {x:frozenset(y) for x,y in adj.items()},faces,flips
def sq(a,b):return dot(a,a,b)
def interval(lo,hi,U):
    B=sq(s,t)
    def show(z):return str(z//10**38)+'.'+str(z%10**38).zfill(38)
    def rnd(a):return isqrt((a*10**38)**2//(B*U**2))
    l=rnd(lo);r=rnd(hi)+1
    assert (l*U)**2*B<=(lo*10**38)**2<=(hi*10**38)**2<(r*U)**2*B
    return show(l),show(r)
def split(ids,p,obs):
    part=defaultdict(list)
    for i in ids:part[obs[i][p]].append(i)
    return [tuple(J) for J in part.values()]
def compute(obs,U=1):
    # FIFO label correction, fixed boundary at destinations and first informative sites.
    @cache
    def cost(p,q):return isqrt(sq(p,q)*U*U)
    book={}
    def solve(ids):
        if ids in book:return book[ids]
        g=G[ids[0]]; common=set(g)
        for i in ids[1:]:common.intersection_update(G[i])
        D={t:0}; interior=set()
        for x in common-{t}:
            parts=split(ids,x,obs)
            if len(parts)>1:D[x]=max(solve(J)[x] for J in parts)
            else:interior.add(x)
        queue=deque(D)
        while queue:
            x=queue.popleft()
            for y in g[x]&interior:
                z=D[x]+cost(y,x)
                if y not in D or z<D[y]:
                    D[y]=z;queue.append(y)
        assert D.keys()==common
        assert all(D[x]==min(D[y]+cost(x,y) for y in g[x]) for x in interior)
        book[ids]=D
        return D
    root=solve(tuple(range(len(G))))[s]
    # A minimizing policy for the rounded costs uses at most n steps per candidate set.
    print('scale',U,'initial blocks',1,'tables',len(book),'root',root,'ratio',interval(root,root+len(G)*max(map(len,G)),U),flush=True)
    cost.cache_clear()
    return book

def replay(name):
    global P,G,A,s,t
    data=json.loads(Path(name).read_text())
    P=list(map(tuple,data['P']));A=data['graphs']
    assert set(data)=={'P','graphs'} and len(P)==204530 and len(A)==2048
    assert all(type(x) is int for w in A for x in w)
    assert {x for w in A for x in w}==set(range(len(P)))
    assert P==sorted(set(P)) and all(0<=x<len(P) for B in A for x in B)
    assert len({frozenset(w) for w in A})==len(A)
    s,t=A[0][:2]
    assert s!=t and all(w[:2]==[s,t] for w in A)
    print(name,'n range',min(map(len,A)),max(map(len,A)),'global coordinates',len(P),'s,t',P[s],P[t],flush=True)
    G=[];F=total=0
    for w in A:
        g,f,k=build(w);G.append(g);F+=len(f);total+=k
    print('reconstructed',len(G),'faces',F,'edges',sum(sum(map(len,g.values())) for g in G)//2,'flips',total,flush=True)
def exact(obs,U=1):
    D=compute(obs,U)
    table={};paths=[];loss=[];issues=0
    I0=tuple(range(len(G)));root=D[I0][s]
    def length(x,y):return isqrt(sq(x,y)*U*U)
    for i,g in enumerate(G):
        I=I0
        x=s;path=[s];L=0
        while x!=t:
            key=x,obs[i][x]
            I=tuple(k for k in I if obs[k][x]==key[1])
            q=min(g[x],key=lambda q:(D[I][q]+length(x,q),q))
            y=table.setdefault(key,q)
            if y!=q:issues+=1
            assert y in g[x] and y not in path
            L+=length(x,y);x=y
            path.append(x)
        loss.append(L);paths.append(path)
    M=max(loss);b=loss.index(M);path=paths[b]
    print('keys',len(table),'conflicts',issues,'longest',M,'index',b,'steps',len(path)-1,'excess above root',M-root)
    assert issues==0 and b==1775 and len(path)==26 and len(table)==51453
    assert M==root==139729109534142017118895639
    assert max(a+len(p)-1 for i,(a,p) in enumerate(zip(loss,paths)) if i!=b)<M
    print('ratio of worst path',interval(M,M+len(path)-1,U))
    print('path (local IDs)',[A[b].index(x) for x in path])
    print('path (global IDs)',path)
    I=I0;cuts=[];slack=[]
    for x,y in zip(path,path[1:]):
        J=next(J for J in split(I,x,obs) if b in J)
        if J!=I:cuts.append((x,len(J)))
        assert D[I][x]==D[J][x]==length(x,y)+D[J][y]
        for z in G[b][x]-{y}:slack.append(length(x,z)+D[J][z]-D[J][x])
        I=J
    print('cuts',cuts,'alternatives',len(slack),'minimum slack',min(slack))
    assert len(slack)==450 and min(slack)==11950722121028067>len(path)-1
    U2=10**36
    radicals=[sq(x,y) for x,y in zip(path,path[1:])]
    lo=sum(isqrt(q*U2**2) for q in radicals)
    print('exact ratio enclosed',interval(lo,lo+len(radicals),U2))
    print('numerator radicands',radicals)
    print('denominator radicand',sq(s,t))
    # Strictly enclose both sums using the separate internal audit's dyadic test.
    scale=10**38
    unit=1<<180
    a=sum(isqrt(q*unit**2) for q in radicals)
    d=isqrt(sq(s,t)*unit**2)
    l=a*scale//(d+1)
    assert l*(d+1)<a*scale<(a+len(radicals))*scale<(l+1)*d
    assert l==195010143969896391705069828084441489614
    assert l*10**11>195010143969*scale
    print('strict bounds per 10^38',l,l+1)
    print('PASS')
if __name__=='__main__':
    import sys
    if sys.argv[1:]!=['polished.json']:
        raise SystemExit('Usage: python -B proof.py polished.json')
    replay('polished.json')
    exact(G)
