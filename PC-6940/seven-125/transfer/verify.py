"""Exact consistency checks of the dimension transfer. Python 3.10+."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path
import runpy

base = runpy.run_path(str(Path(__file__).resolve().parents[2]/'verify.py'))


def constant(n,r):
    return Q(r-1,2*(r+1))*Q(26*(n-3)*(n-4),(n+6)*(n+7))


def counts():
    for n in range(6,101):
        m=2*n+1
        for j in range(n+1):
            x=(-1)**(n+j)*(m-2*j)
            sign=(-1)**(n*(n+1)//2+n*j+j*(j-1)//2)
            assert x%8==(1 if sign==1 else 5)
        if n==6:
            assert constant(6,3)==Q(1,4)
            continue
        assert constant(n,3)==constant(n-1,3)*Q((n-3)*(n+5),(n-5)*(n+7))
        for j in [n-6,n-4]:
            assert j*(m-j)+(m-j)==(j+1)*(m-j-1)+(j+1)
            if n>10:
                continue
            mult=Counter()
            for k in (j-1,j):
                for I in combinations(range(2,m),k):
                    T=I if (k+n)%2==0 else (1,)+I
                    mult[T]+=1
            assert len(mult)==comb(m-1,j)
            assert all(len(T)==j and 0 not in T and z==1 for T,z in mult.items())
    print('Swap signs and recurrence n=6..100, product counts through n=10 passed.')


def overlaps(n,vs):
    # Real integer input columns. For each pair generate only strings that
    # carry the second basis label to the bit complement of the first.
    m=2*n+1
    mask=(1<<n)-1
    tab=[list(base['pauli'](a,n)) for a in range(mask+1)]
    R=[0]*(n+1)
    for v,w in product(vs,repeat=2):
        accum=defaultdict(int)
        for a,b in product(v,w):
            f=a
            phase=0
            for j in range(2*n,0,-2):
                f,p=tab[f][j]
                phase-=p
            assert f==mask^a
            diff=f^b
            flips=[i for i in range(n) if diff>>i&1]
            rest=[i for i in range(n) if not (diff>>i&1)]
            for size in range((n-len(flips))//2+1):
                for pairs in combinations(rest,size):
                    both=tuple(j for i in pairs for j in (2*i+1,2*i+2))
                    for one in product(*[(2*i+1,2*i+2) for i in flips]):
                        for parity in ((),(0,)):
                            I=parity+tuple(sorted(both+one))
                            if len(I)>n:
                                continue
                            h,z=b,phase
                            for j in reversed(I):
                                h,p=tab[h][j]
                                z+=p
                            assert h==f
                            accum[I,z%2]+=v[a]*w[b]*(-1)**((z%4)//2)
        for (I,part),z in accum.items():
            R[len(I)]+=z*z
    assert sum(R)==(1<<n)*sum(z*z for v in vs for z in v.values())**2
    return R


def compare(n,r,R):
    m=2*n+1
    l=n-6
    assert R[l]+R[l+1]<=constant(n,r)*(R[l+2]+R[l+3])
    if n==6:
        return
    def A(j):
        return j*(m-j)*R[j]+(j+1)*(m-j-1)*R[j+1]
    def B(j):
        return (m-j)*R[j]+(j+1)*R[j+1]
    for fn in (A,B):
        assert fn(l)<=constant(n-1,r)*fn(l+2)


def sample(n):
    mask=(1<<n)-1
    for t in [(0,1,2),(0,1,mask),(0,3,mask^7)]:
        R=overlaps(n,[{a:1} for a in t])
        compare(n,3,R)
        g=base['grouped'](t,n)
        g[t]=g.get(t,0)+5
        rhs=14*g[t]
        for j,w in enumerate(R):
            x=(-1)**(n+j)*(2*n+1-2*j)
            if x%8==5:
                rhs+=Q((x-5)*(x+3)*w,1<<n)
        assert rhs==sum(z*z for z in g.values())
    vs=[{0:1,3:-2},{mask:2,mask^5:1},{1:-1,mask^9:1},{3:1,mask:1}]
    for r in (2,3,4):
        compare(n,r,overlaps(n,vs[:r]))
    print(f'n={n}, three determinant identities and six list comparisons passed.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    counts()
    for n in range(6,11):
        sample(n)
