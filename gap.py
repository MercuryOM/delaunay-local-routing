"""Integer empty-circle checks for two individually feasible transitions."""
from itertools import combinations
from fractions import Fraction as F
if not __debug__:raise RuntimeError
S=F(5050)
pts={'s':(-2,0),'t':(14,0),'p':(F(-1,5),F(3,5)),'b':(F(-1,5),F(-3,5)),
     'a':(F(2,5),F(2,5)),'q':(F(3,101),F(-3,1010)),
     'd':(12,F(-193,25)),'z':(F(293,25),F(2,5))}
P={i:(int(x*S),int(y*S)) for i,(x,y) in pts.items()}
assert all(P[i]==(x*S,y*S) for i,(x,y) in pts.items())
def sub(a,b):return tuple(x-y for x,y in zip(P[a],P[b]))
def turn(a,b,c):
    x,y=sub(b,a);u,v=sub(c,a)
    return x*v-y*u
def meet(b,c):
    x,y=P[b];u,v=P[c]
    return F(x*v-u*y,v-y)
def check(ids):
    G={x:set() for x in ids};faces=[];cross=[]
    for a,b,c in combinations(ids,3):
        u,v=sub(b,a);w,z=sub(c,a)
        det=turn(a,b,c);assert det,(a,b,c)
        m=u*u+v*v;n=w*w+z*z
        def pred(j):
            x,y=sub(j,a)
            t=det*(det*(x*x+y*y)-(m*z-n*v)*x-(n*u-m*w)*y)
            assert t,(a,b,c,j)
            return t
        ok=[pred(x) for x in set(ids)-{a,b,c}]
        if min(ok)<0:continue
        face=a+b+c;faces.append(face)
        inter=[]
        for i,j in combinations(face,2):
            G[i].add(j);G[j].add(i)
            if P[i][1]==P[j][1]==0:raise RuntimeError
            if P[i][1]*P[j][1]<=0:inter.append(meet(i,j))
        if inter and min(inter)<max(inter):cross.append((min(inter),max(inter),face))
    cross.sort()
    print(ids,faces,'cut',[s for _,_,s in cross],[(i,sorted(G[i])) for i in 'pa'])
    return G,[set(x) for _,_,x in cross]
def power(i,l,r,y):
    x,v=pts[i];return (x-l)*(x-r)+v*v-2*y*v
T=[(-2,0,0),(0,F(1,10),F(7,20)),(F(3,25),12,F(-193,50))]
for r,ids in zip(T,('spb','pqa','adz')):
    assert all(power(i,*r)==0 for i in ids)
print('old b power',power('b',*T[2]))
assert power('b',*T[2])==-F(46,125)
assert all(power(i,*T[j])>0 for i,j in [('b',1),('q',0),('q',2),('d',1)])
G,A=check('stpbaqz')
H,B=check('stpaqdz')
assert A[:3]==list(map(set,('spb','pbq','paq')))
assert B[:4]==list(map(set,('spq','paq','aqd','adz')))
def last(cut,z):return next(x for x in reversed(cut) if z in x)
assert last(A,'s')==set('spb') and last(A,'p')==set('paq')
assert last(B,'s')==set('spq') and last(B,'p')==set('paq') and last(B,'a')==set('adz')
assert all('t' not in J[x] for J in (G,H) for x in 'spa')
assert 'b' in G['p'] and 'b' not in H['p']
print('PASS')
