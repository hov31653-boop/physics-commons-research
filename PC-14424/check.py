"""PC-14424, Python 3.10+, integer arithmetic only."""
from itertools import permutations
from math import isqrt, prod

if not __debug__:
    raise RuntimeError("Run with assertions")


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n)+1))


def per(M):
    return sum(prod(M[i][j] for i,j in enumerate(p))
               for p in permutations(range(len(M))))


def ryser(M):
    n = len(M)
    return sum((-1)**(n-mask.bit_count()) *
               prod(sum(x for j,x in enumerate(row) if mask >> j & 1)
                    for row in M) for mask in range(1,1 << n))


def double(C):
    n = len(C)
    return [[(-1 if i>=n and j>=n else 1)*C[i%n][j%n]
             + (i%n==j%n)*(1 if i<n and j<n else -1)
             for j in range(2*n)] for i in range(2*n)]


def stack(A,B):
    return [a+b for a,b in zip(A,B)]+[a+[-v for v in b] for a,b in zip(A,B)]


def geometry(q,ell):
    assert prime(q) and q%4==1 and prime(ell) and ell%2
    m = (q+1)//2
    t = m
    while t%ell==0:
        t //= ell
    assert t == 1
    squares = {i*i%q for i in range(1,q)}
    d = next(i for i in range(2,q) if i not in squares)

    def chi(x):
        return 0 if x%q==0 else 1 if x%q in squares else -1

    def mul(u,v):
        a,b = u
        c,e = v
        return ((a*c+d*b*e)%q,(a*e+b*c)%q)

    # Enumerate norm-one elements, then their squares.
    roots = {}
    for x in range(q):
        roots.setdefault(x*x%q,[]).append(x)
    torus = [(x,y) for y in range(q) for x in roots.get((1+d*y*y)%q,[])]
    G = {mul(g,g) for g in torus}
    assert len(G)==m
    u = (1,0)
    v = next((i,1) for i in range(q) if chi(i*i-d)==-1)
    orbits = [[mul(g,w) for g in sorted(G)] for w in (u,v)]
    points = orbits[0]+orbits[1]
    assert len({x*pow(y,-1,q)%q if y else None for x,y in points})==q+1

    def entry(u,v):
        return chi(u[0]*v[1]-u[1]*v[0])
    Q = [[sum(entry(w,p) for p in block) for block in orbits] for w in (u,v)]
    a,b = Q[0]
    assert Q[1]==[b,-a] and a*a+b*b==q and a%2==0 and b%2
    value = per(double(Q))
    assert value%ell == (-8*(1+4*a*a+a**4))%ell
    if ell==3:
        assert value%ell==0
    else:
        assert value%ell
    print("q, order, ell, a, b, residue:",q,2*(q+1),ell,a,b,value%ell)
    if q==5:
        H = double([[entry(u,v) for v in points] for u in points])
        assert all(sum(x*y for x,y in zip(r,s))==len(H)*(i==j)
                   for i,r in enumerate(H) for j,s in enumerate(H))
        raw = ryser(H)
        print("order 12 exact permanent:",raw)
        assert raw%ell==value%ell


for a in range(-2,3):
    for b in range(-2,3):
        assert per(double([[a,b],[b,-a]]))==8*(b*b-2*a*a+a*a*b*b)
print("bidegree bound (4,4), interpolation tests: 25")
for q,ell in [(5,3),(17,3),(53,3),(673,337),(1093,547),(1153,577)]:
    geometry(q,ell)

# Both quotient factors in the translation construction.
D = double([[0]])
K = stack(D,D)
assert per(D)==0 and per(K)==8
print("single and paired quotient permanents:",per(D),per(K))
# Independent matching enumeration on the 4 regular orbits at q=5.
q = 5
Q = [[(0,1,-1,-1,1)[(i-j)%q] for j in range(q)] for i in range(q)]
H0 = double(Q)
F = stack(H0,H0)
from itertools import product
total = 0
for perm in permutations(range(4)):
    for shifts in product(range(q), repeat=4):
        total += prod(F[q*i+x][q*perm[i]+(x+shifts[i])%q]
                      for i in range(4) for x in range(q))
assert total==8
print("order 24 translation-fixed signed sum:",per(K)*total)

# A second direct test, q=9 in F_3[i] with i^2=-1.
# The quadratic character is the norm read as 0, +1, -1.
def chi9(i,j):
    t = ((i//3-j//3)**2+(i%3-j%3)**2)%3
    return (0,1,-1)[t]


C9 = [[chi9(i,j) for j in range(9)]+[1] for i in range(9)]+[[1]*9+[0]]
H9 = double(C9)
assert all(sum(x*y for x,y in zip(r,s))==20*(i==j)
           for i,r in enumerate(H9) for j,s in enumerate(H9))
neg = [sum(1<<j for j,v in enumerate(row) if v<0) for row in H9]
val = 0
for mask in range(1,1<<20):
    size = mask.bit_count()
    val += (-1)**size*prod(size-2*(mask&r).bit_count() for r in neg)
print("order 20 exact permanent:",val,"residue mod 5:",val%5)
assert val%5 == 72%5

