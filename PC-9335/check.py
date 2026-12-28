"""PC-9335. Exact enumeration and a labelled d=5 phase classifier.
Call canonical5(L,M,Z,h) with row-major 5x5 integer arrays. L,M use symbols
0..4 and Z contains exponents of exp(2*pi*i/h) on the (row,column) cells.
"""
from math import gcd
from itertools import permutations, product
n=5
base=tuple(range(n))
perms=list(permutations(base))

def latin(L=None):
    # First row canonical. Reduce first column only for the first square.
    rows=[base]
    def rec(i):
        if i==n:
            yield tuple(rows)
            return
        for r in perms:
            if L is None and r[0]!=i:
                continue
            if any(a[j]==r[j] for a in rows for j in base):
                continue
            if L is not None and any(L[k][rows[k].index(r[j])]==L[i][j]
                                     for j in base for k in range(i)):
                continue
            rows.append(r)
            yield from rec(i+1)
            rows.pop()
    yield from rec(1)

def affine(lam):
    for y in perms:
        if y[0]: continue
        for x in perms:
            if x[0]: continue
            L=tuple(tuple(y.index((a+b)%5) for b in y) for a in x)
            if any(L[i][0]!=i for i in base): continue
            M=tuple(tuple(y.index((a*pow(lam,-1,5)+b)%5) for b in y)
                    for a in x)
            yield L,M



actions = [tuple((a*i+b)%5 for i in base) +
           tuple(5+(a*i+c)%5 for i in base)
           for a in (1,2,3,4) for b,c in product(base,repeat=2)]


def orbit(w,h):
    return {tuple((w[j]-w[g[0]])%h for j in g) for g in actions}


def canonical5(L,M,Z,h):
    if type(h)!=int or h<1:
        raise ValueError("positive integer phase order required")
    for U in (L,M,Z):
        if len(U)!=5 or any(len(r)!=5 or any(type(t)!=int for t in r) for r in U):
            raise ValueError("expected a 5x5 integer table")
    for U in (L,M):
        if not all(sorted(r)==list(base) for r in list(U)+list(zip(*U))):
            raise ValueError("invalid Latin square")
    if len({(L[i][j],M[i][j]) for i,j in product(base,repeat=2)})!=25:
        raise ValueError("squares are not orthogonal")
    for y in perms:
        if y[0]: continue
        # L maps to x+y. Its first row fixes its symbol relabeling.
        x = [y[L[0].index(L[i][0])] for i in base]
        if any(y[L[0].index(L[i][j])]!=(x[i]+y[j])%5
               for i,j in product(base,repeat=2)):
            continue
        for lam in (2,3,4):
            if any(lam*y[M[0].index(M[i][j])]%5!=(x[i]+lam*y[j])%5
                   for i,j in product(base,repeat=2)):
                continue
            w = tuple(sum(Z[i][j] for i,j in product(base,repeat=2)
                          if (x[i]+a*y[j])%5==t)%h
                      for a in (2,3,4) if a!=lam for t in base)
            assert len(w)==10 and (sum(w[:5])-sum(w[5:]))%h==0
            return lam,min(orbit(w,h))
    raise AssertionError("affine classification failed")


def burnside(h):
    value = h**8+33*h**4+50*h**2+16*gcd(h,5)**2
    assert value%100==0
    return value//100


def enumerate_records(h):
    # U0=0 fixes the common shift. Solve for V4 from equal totals.
    seen = set()
    count = 0
    for tail in product(range(h),repeat=8):
        w = (0,)+tail+((sum(tail[:4])-sum(tail[4:]))%h,)
        if w in seen:
            continue
        block = orbit(w,h)
        assert not seen.intersection(block)
        seen.update(block)
        count += 1
    assert len(seen)==h**8 and count==burnside(h)
    print("phase order, orbits per support, total:",h,count,3*count)


def block_test():
    # Unphased support on F3 x F3, outputs x+y, x+2y.
    # Fourier on the low trit only, with both input factors negated.
    # For matrix A (and B) the low-trit exponent is -x*i.
    # C and D use +x*i. All nonzero magnitudes are 1/sqrt(3).
    def add(a,b,t):
        return 3*((a//3+t*(b//3))%3)+(a+t*b)%3
    def exponent(a,b,sign):
        return sign*a*b%3 if a//3==b//3 else None
    def pair(a,b):
        return None if a is None or b is None else (a+b)%3
    nonzero = 0
    for x,y,i,j in product(range(9),repeat=4):
        lhs = pair(exponent(x,i,-1),exponent(y,j,-1))
        rhs = pair(exponent(add(x,y,1),add(i,j,1),1),
                   exponent(add(x,y,2),add(i,j,2),1))
        assert lhs==rhs
        nonzero += int(lhs is not None)
    assert nonzero==729
    print("order 9, size 3 blocks: 6561 coefficient matches,",nonzero,"nonzero")


def section_test():
    # Build the corner representative from the normalized record and
    # verify that reclassification returns the identical key.
    for lam,h in product((2,3,4),(2,5,10,11)):
        r,s = [a for a in (2,3,4) if a!=lam]
        L = [[(x+y)%5 for y in base] for x in base]
        M = [[(x+lam*y)%5 for y in base] for x in base]
        Z = [[(x*x+y+3)**3+x*y*y for y in base] for x in base]
        t,w = canonical5(L,M,Z,h)
        def entry(u,v):
            if u and v: return 0
            if u: return w[u]
            if v: return w[5+v]
            return w[0]-sum(w[6:])
        R = [[entry((x+r*y)%5,(x+s*y)%5) for y in base] for x in base]
        assert canonical5(L,M,R,h)==(t,w)
    print("corner representative round trips: 12")


def tests():
    squares=list(latin())
    pairs={(L,M) for L in squares for M in latin(L)}
    sets=[set(affine(l)) for l in (2,3,4)]
    print("reduced Latin squares, normalized pairs, split:",
          len(squares),len(pairs),list(map(len,sets)))
    assert len(squares)==56 and len(pairs)==18
    assert pairs==set.union(*sets) and sum(map(len,sets))==18
    assert len(set(actions))==100
    for lam,group in zip((2,3,4),sets):
        for L,M in group:
            zero=[[0]*5 for i in base]
            assert canonical5(L,M,zero,7)==(lam,(0,)*10)
            single=[[int(i==j==0) for j in base] for i in base]
            assert canonical5(L,M,single,7)!=(lam,(0,)*10)
            # Relabel all parties and change each of the four local phases.
            Z=[[i*i*j+j*j*i*i+3*i*j+j**3*i for j in base] for i in base]
            U=(3,1,4,0,2)
            V=(2,4,1,0,3)
            L1=[[V[L[i][j]] for j in V] for i in U]
            M1=[[U[M[i][j]] for j in V] for i in U]
            Z1=[[Z[i][j]+i+2*j*j+L[i][j]**3+M[i][j] for j in V] for i in U]
            assert canonical5(L1,M1,Z1,7)==canonical5(L,M,Z,7)
    print("support, gauge, relabeling and one-cell controls passed")
    block_test()
    section_test()
    for h in (1,2,3,5):
        enumerate_records(h)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    tests()
