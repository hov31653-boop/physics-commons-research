"""Finite consistency checks for the joint substitution proof. Python 3.9+."""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt, lcm

if not __debug__:
    raise RuntimeError("run without -O")

N = 60
# E by four independent ordinary partition factors
E = [1]+[0]*N
for m in range(1,N+1):
    for _ in range(4):
        for j in range(m,N+1):
            E[j] += E[j-m]
H = [E[j]+2*sum(E[j-u*u] for u in range(1,isqrt(j)+1)) for j in range(N+1)]
assert H[:4]==[1,6,22,68], H[:4]
print("H[0:8]",H[:8])

for p in (7,11,13,17,19,23):
    for a in range(1,p):
        counts = Counter(a*(i*i-j*j)%p for i in range(p) for j in range(p))
        assert counts[0]==2*p-1 and all(counts[i]==p-1 for i in range(1,p))
print("Gauss sum squared norms checked for six primes")

pairs = [(1,1),(4,2),(9,3),(16,4),(3,2)]
n = 2*lcm(*(b for a,b in pairs))*24
M = n*n//4
assert max(Q(a,4*b*b) for a,b in pairs)==Q(1,4)
for a,b in pairs:
    k=n//(2*b)
    if a*k*k<M:
        assert 90+Q(a,4*b*b)*(n+7)**2 < M-N
        continue
    assert a*k*k==M and k>N
    # Substitute Q^a directly at this even V order in the supplied band
    band = {a*(k*k-m):H[m] for m in range(N+1)}
    g = [H[i//a] if i%a==0 else 0 for i in range(N+1)]
    assert all(band.get(M-j,0)==g[j] for j in range(N+1))
    B=5
    # Compare application of the shifted operator with coefficient extraction
    op=Counter()
    for d in range(B+1):
        for m,c in enumerate(g):
            op[m+B-d] += (M-m)**2*n**3*(1+d)*c
    for j in range(N-B+1):
        assert op[j+B]==sum((1+d)*(M-j-d)**2*n**3*band.get(M-j-d,0)
                            for d in range(B+1))
print("Four equal slopes and one smaller slope checked at n =",n)
print("Shifted operator agrees for deficits 0 through",N-B)

