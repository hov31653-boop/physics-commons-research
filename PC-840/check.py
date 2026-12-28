"""Exact finite cross-checks, Python 3.10+."""
from itertools import combinations, product
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run with assertions")


def half_splits():
    # Choose totals of used cells in blocks (row bit, column bit).
    # The classical symbol bit is their XOR.
    counts = set()
    for t in product(range(3),repeat=4):
        a,b,c,d = t
        remaining = [(5-u,5-v) for u,v in
                     ((a+b,c+d),(a+c,b+d),(a+d,b+c))]
        if min(min(pair) for pair in remaining)<2:
            continue
        counts.add(sum(t))
        if sum(t)==5:
            small = tuple(r.index(2) for r in remaining)
            assert all(sorted(r)==[2,3] for r in remaining)
            i,j,k = small
            assert i^j==k and t[2*i+j]==2
            assert F(5,2)-t[2*i+j]==F(1,2)
    print("multiplicities passing all three half splits:",sorted(counts))
    assert max(counts)==5


def cube():
    pts = list(product(range(2),repeat=3))
    def dist(x,y):
        return sum(a!=b for a,b in zip(x,y))
    valid = []
    for k in range(1,9):
        for S in combinations(pts,k):
            # Different cells cannot coincide in two labels.
            if any(dist(x,y)<2 for x,y in combinations(S,2)):
                continue
            if not any(dist(x,y)==3 for x,y in combinations(S,2)):
                continue
            valid.append(S)
            assert len(S)==2
    print("minority configurations with a complementary pair:",len(valid))
    assert len(valid)==4
    # Two rank-one projections with unit vectors of inner product -1/2.
    # Rational coordinates use the vectors themselves as a nonorthogonal basis.
    G = ((1,F(-1,2)),(F(-1,2),1))
    v = (1,1)
    a,b = [sum(x*y for x,y in zip(row,v)) for row in G]
    assert a+b==1 and a*a==b*b==F(1,4)
    assert (a,b)==tuple(F(x,2) for x in v)


def counts():
    for h in range(11):
        lo = min(N for N in range(101) for s in range(N-h+1)
                 if 2*h<=4*s and 100<=4*N+h-3*s)
        assert lo>=25+(h>0)
        print("fivefold rays, cardinality lower bound:",h,lo)


half_splits()
cube()
counts()
