"""Finite consistency checks for the sharp quarter cutoff."""
from itertools import combinations_with_replacement, product


def generator(n,j,v):
    # Vertex and phase exponent modulo four. Generator zero is all Z.
    if not j:
        return v,2*v.bit_count()%4
    bit = 1 << ((j-1)//2)
    phase = 2*(v & (bit-1)).bit_count()
    if j%2 == 0:
        phase += 1+2*bool(v & bit)
    return v^bit,phase%4


def anti(n,v,phase):
    phase = -phase
    for j in range(2,2*n+1,2):
        v,p = generator(n,j,v)
        phase += p
    return v,phase%4


def check(n):
    d = 2**n
    m = 2*n+1
    for v in range(d):
        a,b = anti(n,v,0)
        for j in range(m):
            r,s = generator(n,j,a)
            assert anti(n,*generator(n,j,v)) == (r,(b+s+2*n)%4)
    for j in range(n+1):
        assert 4*j-6 == -8*(j==0)+2*(-1)**j+4*(j-2+j%2)*(j>=3)
    counts = []
    for coeff in combinations_with_replacement(range(3),n):
        if sum(coeff)!=2:
            continue
        sums = [sum(a*b for a,b in zip(sign,coeff)) for sign in product((1,-1),repeat=n)]
        assert set(sums)<={-2,0,2}
        counts.append(sums.count(2))
    assert sorted(counts)==[d//4,d//2]
    for k in counts:
        terms = sum(generator(n,j,v)[0]<k for v in range(k) for j in range(m))
        assert terms*d==k*((m-6)*d+8*k)
    return m*d


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Assertions required.")
    tests = sum(check(n) for n in range(2,11))
    print(f"Verified {tests} antiunitary sign tests for n=2..10.")
    print("Deficit coefficients, equality multiplicities and all 18 subcubes passed.")
