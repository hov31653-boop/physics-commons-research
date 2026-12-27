"""Independent verifier for Yue Ma's pinned Lorenz certificate. Python 3.10+."""
import json, sys, urllib.request
from fractions import Fraction as F
from collections import defaultdict
url = "https://raw.githubusercontent.com/yuema137/physics-commons-tasks/505c40c07d4403eda844016f6f4654ad573e17d2/results/lorenz-x2z-sharp-bound/certificate_8.json"
if not __debug__: raise RuntimeError("Assertions must be enabled")
with (open(sys.argv[1],"rb") if len(sys.argv)>1 else urllib.request.urlopen(url,timeout=45)) as stream:
    j=json.load(stream)
def rat(pair): return F(*map(int,pair))
def add(a,b): return tuple(x+y for x,y in zip(a,b,strict=True))
# vector field in X=x/8, Y=y/8, Z=z/27
fields=[{(0,1,0):10,(1,0,0):-10},{(1,0,0):28,(0,1,0):-1,(1,0,1):-27},
        {(1,1,0):F(64,27),(0,0,1):F(-8,3)}]
p=defaultdict(F,{(0,0,0):1944,(2,0,1):-1728})
for e,c in zip(j["V_monomials"],j["V_coeffs"],strict=True):
    for i,n in enumerate(e):
        if n:
            a=e.copy()
            a[i]-=1
            for b,v in fields[i].items(): p[add(a,b)]-=rat(c)*n*v

def positive(W,t):
    A=[[v-t*(i==k) for k,v in enumerate(row)] for i,row in enumerate(W)]
    for i,row in enumerate(A):
        if row[i]<=0: return False
        for r in A[i+1:]:
            f=r[i]/row[i]
            for k in range(i+1,len(A)): r[k]-=f*row[k]
    return True

for block in ["even","odd"]:
    m=list(map(tuple,j["monomials_"+block]))
    B,W=([[rat(v) for v in row] for row in j[key+"_"+block]] for key in ["B","W"])
    assert W==list(map(list,zip(*W,strict=True))) and len(B)==len(m)==len(W)+1
    cols=[{e:v for e,v in zip(m,col,strict=True) if v} for col in zip(*B,strict=True)]
    assert len(cols)==len(W) and len(set(m))==len(m)
    if block=="even":
        assert {(0,0,1):1,(0,0,0):-1} in cols
        assert {(2,0,0):1,(0,0,0):F(-9,8)} in cols
    else: assert {(0,1,0):1,(1,0,0):-1} in cols
    for a,row in zip(cols,W):
        for b,w in zip(cols,row):
            for e,u in a.items():
                for h,v in b.items(): p[add(e,h)]-=w*u*v
    assert positive(W,0)
    t=F(1)
    while not positive(W,t): t/=2
    print(block,len(W),"positive definite after subtracting",t,"times I")
assert not any(p.values())
print("All",len(p),"coefficient residuals vanish.")
