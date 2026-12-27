"""PC-5143. Run with Python 3.10+ and assertions enabled.
Input A from Cardenes Wuttig and Tindall (2609.40311, Eqs. 8-10).
Input B is Yu's SECOND in enumerate12.py, see README for the pinned version.
"""
from itertools import combinations

if not __debug__:
    raise RuntimeError("Assertions required")

A = (
    (0,) * 12,
    (0, 2, 5, 2, 2, 4, 5, 0, 0, 0, 5, 4),
    (0, 5, 5, 2, 4, 3, 5, 0, 0, 3, 1, 0),
    (0, 3, 5, 5, 2, 3, 3, 3, 2, 5, 5, 3),
)
B = (
    (0,) * 12,
    (0, 0, 0, 1, 0, 2, 2, 5, 0, 4, 2, 3),
    (0, 0, 0, 2, 4, 0, 2, 2, 0, 2, 0, 4),
    (0, 0, 0, 3, 4, 2, 0, 3, 0, 0, 2, 1),
)

def rows(w):
    z = [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
    for i,j in combinations(range(4),2):
        v = [a-b for a,b in zip(w[i],w[j])]
        for t in range(1,12):
            h = [(x+2*(t//2))%12 ^ (t%2) for x in range(12)]
            for c in range(2):
                r = [0]*33
                s = 0
                for x,y in enumerate(h):
                    a = z[(v[y]-v[x])%6][c]
                    s += a
                    for k,b in [(i,a),(j,-a)]:
                        if k and y: r[11*(k-1)+y-1] += b
                        if k and x: r[11*(k-1)+x-1] -= b
                assert s==0
                yield r

def minor(m):
    # Row pivoting selects one full-size minor. Bareiss elimination.
    m = [r[:] for r in m]
    d = 1
    for k in range(33):
        h = next(i for i in range(k,len(m)) if m[i][k])
        m[k],m[h] = m[h],m[k]
        a = m[k][k]
        for r in m[k+1:]:
            b = r[k]
            for j in range(k+1,33):
                q,e = divmod(a*r[j]-b*m[k][j],d)
                assert not e
                r[j] = q
            r[k] = 0
        d = a
    return abs(d)


def root(k):
    # Coordinates of z^k modulo z^4-z^2+1
    a,b,c,d = 1,0,0,0
    for _ in range(k%12):
        a,b,c,d = -d,a,b+d,c
    return a,b,c,d


def scaled_sum(terms):
    v = [0]*4
    for b,k in terms:
        v = [(x+b*y)%11 for x,y in zip(v,root(k))]
    return tuple(v)


def exceptional():
    # C is normalized to 1 in the bin receiving two terms.
    assert [(i,j) for i in range(12) for j in range(i,12)
            if tuple(x+y for x,y in zip(root(i),root(j)))==root(0)] == [(2,10)]
    # A signed scalar multiple of another root, mod 11.
    assert [(e,k) for e in range(1,11) for k in range(12)
            if scaled_sum([(e,k)])==root(0)] == [(1,0),(10,6)]
    tested = survivors = 0
    for a in range(11):
        for b in range(11):
            delta = (a,(b-a)%11,(-b)%11)
            if 0 in delta or len(set(delta))<3:
                continue
            for k in range(12):
                tested += 1
                # r times S and r times bar(S) must each be real mod 11.
                if all(scaled_sum([(a,k+h),(b,k-h),(-a,-k-h),(-b,-k+h)])
                       ==(0,0,0,0) for h in [4,-4]):
                    survivors += 1
    print("regular triples with distinct nonzero differences, including r:",tested)
    print("surviving both projection tests:",survivors)
    assert tested and not survivors


exceptional()
for label,w,a,b in (("A",A,22,14),("B",B,25,13)):
    m = list(rows(w))
    assert len(m)==132 and all(len(r)==33 for r in m)
    d = minor(m)
    assert d==2**a*3**b
    print(label,"autocorrelations OK, absolute minor",d,"= 2^%d * 3^%d"%(a,b))

