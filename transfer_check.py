"""Finite-volume transfer bound. Exact arithmetic for constants only."""
from fractions import Fraction as F
from itertools import product

x = F(1,1024)
beta = F(1,2048)
S = (1+x)/(1-x)**3
# rank / trial dimension <= (2^(1/16-1/12) S)^B
assert S**48 < 2
assert S**48/2 < F(3,4)
assert F(3,4)**(3*8**3//48) < F(1,2)
assert 1/(320*beta)-4 > 2
assert F(13,3)+6*beta < 5  # exp(3 beta) < 2^(6 beta)
assert 2*80**2 <= 4*9*19**2
for N in [8,10,12]:
    edges=set()
    for i,j,k in product(range(0,N,2),range(0,N,2),range(N)):
        for e in [(i,j,k,0),(i,j+1,k,0),(i,j,k,1),(i+1,j,k,1)]:
            assert e not in edges
            edges.add(e)
    assert len(edges)==N**3
print("rank factor to power 48 < 3/4, diagonal margin =",1/(320*beta)-4)
print("packing checks passed, exponent per BN =",F(13,3)+6*beta)
