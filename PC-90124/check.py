"""Python 3.10+. Supply the pinned candidate842.txt from #3485."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
from hashlib import sha256
from itertools import combinations, accumulate
import sys

here = Path(__file__).resolve().parent
raw = Path(sys.argv[1]).read_bytes().replace(b'\r\n', b'\n')
assert sha256(raw).hexdigest() == '01e23a666796f78e19d08acac1f718c2bcabd712947c54f45dcf00a90218ddf9'
D = 10**15
N = 842
def dot(a,b):
    return sum(i*j for i,j in zip(a,b))

def grid(line):
    x = list(map(F,line.split(',')))
    assert len(x)==12
    n = dot(x,x)
    assert n>0
    return [(1 if t>=0 else -1)*isqrt(int(D*D*t*t/n)) for t in x]

X = list(map(grid,raw.decode().splitlines()))
assert len(X)==N
lo,hi = F('0.50089994'),F('0.5009')
edges=[]
for i,j in combinations(range(N),2):
    g = dot(X[i],X[j])
    if g*10**8 > 50089995*D*D:
        assert lo*D*D < g-8*D and g+8*D < hi*D*D
        edges.append((i,j))
assert len(edges)==8834
print('edges',len(edges))

def table(name):
    return [list(map(int,line.split())) for line in
            (here/name).read_text().splitlines()]

E=set(edges)
cover=[0]*N
cost=0
for w,*cl in table('cover.txt'):
    assert w>0 and cl==sorted(set(cl)) and 0<=min(cl)<=max(cl)<N
    assert all(pair in E for pair in combinations(cl,2))
    cost+=w
    for i in cl:
        cover[i]+=w
kept=cost//min(cover)
assert kept==281
print('cover cost',cost,'min coverage',min(cover),'moved',N-kept)
a=F(8656,10000)
assert a*a>1-lo*lo
t=F('0.000519')
assert lo-2*a*t-(1+hi)*t*t>F(1,2)
steps=[519]*(N-kept)+[0]*kept

def profile(weights):
    assert len(weights)==len(edges) and min(weights)>=0
    S=sum(weights)
    assert S>0
    d=[0]*N
    R=[[0]*12 for _ in range(N)]
    for w,(i,j) in zip(weights,edges):
        for p,q in ((i,j),(j,i)):
            d[p]+=w
            for l in range(12):
                R[p][l]+=w*(10000*X[q][l]-5009*X[p][l])
    L=F(sum(isqrt(dot(r,r))+1+4*15009*deg for r,deg in zip(R,d)),10000*D*S)
    sums=[0]+list(accumulate(sorted(d,reverse=True)))
    for k in range(N):
        A=F(sums[k],S)
        def ok(j):
            t=F(j,10**6)
            return lo-F(1,2)>L*t+(1+hi)*t*t+A*(hi-F(1,2)+a*t)
        if not ok(steps[k]+1):
            continue
        left,right=steps[k]+1,100000
        while left+1<right:
            mid=(left+right)//2
            if ok(mid):
                left=mid
            else:
                right=mid
        steps[k]=left

W=table('weights.txt')
assert len(W)==len(edges) and all(len(row)==7 for row in W)
for weights in zip(*W):
    profile(weights)
print('rank, strict lower bound in millionths')
for k in (0,1,2,4,10,25,50,100,200,250,560):
    print(k+1,steps[k])
print('sum lower bound in millionths',sum(steps))

