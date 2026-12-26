"""Strict decimal endpoints from integer coordinates, independently of proof.py's ratio helper."""
import json
from pathlib import Path
from math import isqrt
if not __debug__:raise RuntimeError("enable assertions")
def norm(a,b):return (a[0]-b[0])**2+(a[1]-b[1])**2
def check(filename,i,local,amount,q):
    D=Path(filename).read_bytes()
    z=json.loads(D)
    P=[z['P'][j] for j in z['graphs'][i]]
    assert local[0]==0 and local[-1]==1
    rad=[norm(P[j],P[k]) for j,k in zip(local,local[1:])]
    assert sum(map(isqrt,rad))==amount
    u=2**205
    lo=sum(isqrt(z*u*u) for z in rad);d=isqrt(norm(P[0],P[1])*u*u)
    assert q*(d+1)<lo*10**38<(lo+len(rad))*10**38<(q+1)*d
    print('PASS',filename,i,len(rad),'strictly between',q,q+1,'in 1e-38 units')
check('real12.json',6399,[0,3,2,5,10,11,12,16,17,18,23,24,25,26,31,71,132,190,230,255,271,280,286,1],209160806626412674332362459,195740960080779475436876047269616152128)
check('real11.json',1271,[0,2,3,5,275,15,16,17,21,22,23,24,29,68,124,176,212,213,214,238,253,260,1],122243417520757564559721523,195513253577856986324914477554764156565)
