"""Arithmetic checks for PC-15105. No assumed solution vector is needed."""
from itertools import product
from math import factorial


def convolution(a,b):
    n = len(a)
    return [sum(a[i]*b[(j-i)%n] for i in range(n)) for j in range(n)]


def compositions(n,r):
    if r==1:
        yield (n,)
    else:
        for t in range(n+1):
            for c in compositions(n-t,r-1):
                yield (t,)+c


def check_universal(p):
    # Exact coefficients in Z[w_0,...,w_(p-1)][X]/(X^p-1).
    tests = 0
    for alpha in compositions(p,p):
        coeff = factorial(p)
        for t in alpha:
            coeff //= factorial(t)
        index = sum(i*t for i,t in enumerate(alpha))%p
        # In W^p - W(1)^p the two terms cancel or are both 0 mod p.
        assert index==0 or coeff%p==0
        tests += 1
    print("p, monomials checked:",p,tests)


def check_signs(p,q,l):
    # Work in a finite field containing roots of orders p and q.
    # Use a character row and its reciprocal. This tests inversion and
    # signs in the bilinear pairings, not the existence of an unbiased ray.
    assert all(l%i for i in range(2,l))
    def root(n):
        return next(r for r in range(2,l) if pow(r,n,l)==1)
    u,v = root(p),root(q)
    def array(sign):
        return [[sum(pow(v,sign*(i*t+t*t+j*t),l) for t in range(q))%l
                 for j in range(q)] for i in range(p)]
    W,V = array(1),array(-1)
    for a,b in product(range(p),repeat=2):
        assert sum(W[a][j]*V[b][j] for j in range(q))%l==q*q*(a==b)%l
    for j in range(q):
        w = [W[i][j] for i in range(p)]
        z = [V[-i%p][j] for i in range(p)]
        wz = convolution(w,z)
        for k in range(p):
            def evaluate(a):
                return sum(x*pow(u,k*i,l) for i,x in enumerate(a))%l
            left = sum(W[i][j]*pow(u,k*i,l) for i in range(p))
            right = sum(V[i][j]*pow(u,-k*i,l) for i in range(p))
            assert evaluate(wz)==left*right%l
        h = w
        for _ in range(p-1):
            h = convolution(h,w)
        assert [x%p for x in convolution(h,z)]==[sum(w)**p*y%p for y in z]
    print("pairing and reversal checks:",p,q,"mod",l)


if not __debug__:
    raise RuntimeError("Run with assertions enabled")
for p in [2,3,5,7,11]:
    check_universal(p)
for param in [(2,11,23),(3,7,43),(5,7,71),(7,11,463)]:
    check_signs(*param)

