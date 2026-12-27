"""Arithmetic audit for the real MUB basis-action kernel."""
from fractions import Fraction as Q
from math import isqrt

def check(n):
    d=16*n*n
    h=d//2+1
    s=isqrt(d)
    assert s*s==d and s%4==0
    # Signed permutations of odd prime order can only have one fixed ray
    # per basis in the nonidentity case.
    assert [a for a in range(d) if h*a-d//2==(a*a+a)//2]==[1]
    # Character bound for nonzero trace (which must be even).
    possible=[]
    for a in range(2,d,2):
        b=2*h*a-d-a*a
        if abs(b)<=d:
            possible.append((a,b))
    assert possible==[(2,d)]
    # Gram rank estimate for odd primes. Test p=3 and the strongest p>=5.
    lower=Q(h*h,h+Q(h*(h-1),d))
    assert lower==Q(d+2,3)
    assert lower>1+Q(d-1,5)
    # Mod 2, a zero-diagonal all-ones-off-diagonal matrix S satisfies
    # S^2 = S and is nonzero, conflicting with the two even eigenvalues.
    assert h%2 and (h-2)%2 and (h-1)%2==0 and (s//2)%2==0
    # The only fixed-ray counts in the trace-zero case.
    assert [(d+b)//2 for b in (-d,0,d)]==[0,d//2,d]
    assert d//4%2==0
    if n&(n-1)==0:
        return
    m=d&-d
    assert h>2*m
    # For dimension 144 exhaust all orders up to the ambient signed
    # permutation 2-part. The inequality excludes all k>m.
    if n==3:
        admissible=[]
        for i in range(2*d-1-d.bit_count()+1):
            k=1<<i
            if k<=m or h*(k//m-1)<=k-1:
                admissible.append(k)
        assert admissible==[1,2,4,8,16]
        print('d=144, possible orders after count',admissible)
        print('at k=32, exceptional elements required',h,'available at most',31)
    print('dimension',d,'bases',h,'order bound',m,'minimum orbits per basis',d//m)

if __name__=='__main__':
    for n in range(1,17):
        check(n)
    print('scalar checks passed for n=1,...,16')
