"""Independent finite checks for the analytic PC-90446 proof, Python 3.10+."""
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def determinant_test():
    # Both sides are polynomials of degree at most six in each variable.
    # The rotation matrix is scaled by the quaternion squared norm.
    samples = 0
    for d,a,b,c in product(range(-3,4), repeat=4):
        R = ((d*d+a*a-b*b-c*c, 2*(a*b-c*d), 2*(a*c+b*d)),
             (2*(a*b+c*d), d*d-a*a+b*b-c*c, 2*(b*c-a*d)),
             (2*(a*c-b*d), 2*(b*c+a*d), d*d-a*a-b*b+c*c))
        # Mode 0 is the reference triad. Mode 1 has columns of R.
        def dot(i, j, h, k):
            assert j != k
            if i == h:
                return 0
            return R[j][k] if i == 0 else R[k][j]
        rows = []
        for p,q,r in ((0,0,1),(0,1,0),(1,0,0)):
            rows.append([dot(p,0,r,1),dot(q,1,p,2),dot(r,2,q,0)])
        det = 0
        for u,v,w in permutations(range(3)):
            sign = (v-u)*(w-u)*(w-v)//2
            det += sign*rows[0][u]*rows[1][v]*rows[2][w]
        assert det == -16*sum((x*y*z)**2 for x,y,z in combinations((d,a,b,c),3))
        samples += 1
    print("determinant interpolation grid:", samples, "exact matches")


def graph_test(n):
    vertices = range(n)
    pairs = list(combinations(vertices,2))
    count = connected = survivors = 0
    for colors in product(range(4), repeat=len(pairs)):
        # 0 means no edge. Delete one color and test all cuts.
        g = dict(zip(pairs,colors))
        count += 1
        def crosses(mask, banned):
            return any(k and k != banned and ((mask >> i) ^ (mask >> j)) & 1
                       for (i,j),k in g.items())
        if not all(crosses(mask, banned) for banned in (1,2,3)
                   for mask in range(1, 2**(n-1))):
            continue
        connected += 1
        if all(0 in (g[i,j],g[j,k],g[i,k]) or g[i,j]==g[j,k]==g[i,k]
               for i,j,k in combinations(vertices,3)):
            survivors += 1
    print("classes, graphs, robustly connected, also triangle condition:",
          n, count, connected, survivors)
    assert survivors == 0


def pentagon_test():
    # Work in Z[z]/(z^4+z^3+z^2+z+1), z a primitive fifth root.
    # Twice cos(theta_j) has square with nonzero mode 2.
    def moment(k):
        coeff = [0]*5
        for j in range(5):
            coeff[(j*k)%5] += 1
        return tuple(t-coeff[4] for t in coeff[:4])
    zero = (0,0,0,0)
    assert all(moment(2+k)==zero for k in (-1,0,1))
    val = tuple(sum(row) for row in zip(moment(4),moment(2),moment(2),moment(0)))
    print("mode 2 sum for squared doubled cosine:",val)
    assert val == (5,0,0,0)


determinant_test()
pentagon_test()
for n in range(2,5):
    graph_test(n)

def moment_test():
    # Test the change of coordinates (2) with asymmetric integer contrasts
    # on five rows. Divide every rank-one term by both column squared norms.
    from fractions import Fraction
    I = range(5)
    P = range(4)
    def contrasts(order, cols):
        return [[int(i<k)-k*int(i==k) for k in cols] for i in order]
    B = contrasts(I, (1,2,3,4))
    C = contrasts((3,1,2,4,0), (4,1,2,3))
    D = contrasts((2,0,3,4,1), (3,2,4,1))
    def vdot(u,v):
        return sum(a*b for a,b in zip(u,v))
    def norm(F,p):
        return sum(row[p]**2 for row in F)
    # Cyclic coordinate axes with individual signs, z = -x cross y.
    x = [(1,0,0),(0,1,0),(0,0,1),(-1,0,0)]
    y = [(0,1,0),(0,0,1),(1,0,0),(0,0,1)]
    z = [(0,0,-1),(-1,0,0),(0,-1,0),(0,-1,0)]
    def matrix(E,F,axes):
        return [[tuple(sum(Fraction(E[i][p]*F[j][p]*axes[p][d],
                                    norm(E,p)*norm(F,p)) for p in P)
                       for d in range(3)) for j in I] for i in I]
    L,M,N = matrix(B,C,x),matrix(C,D,y),matrix(D,B,z)
    vals = {(i,j,k): vdot(L[i][j],M[j][k])+vdot(M[j][k],N[k][i])
            +vdot(N[k][i],L[i][j]) for i,j,k in product(I,repeat=3)}
    def T(F,p,q,r):
        return Fraction(sum(f[p]*f[q]*f[r] for f in F),norm(F,p)*norm(F,r))
    nonzero = 0
    for p,q,r in product(P,repeat=3):
        lhs = sum(B[i][p]*C[j][q]*D[k][r]*v for (i,j,k),v in vals.items())
        rhs = (vdot(x[p],y[r])*T(C,p,q,r)+vdot(y[q],z[p])*T(D,q,r,p)
               +vdot(z[r],x[q])*T(B,r,p,q))
        assert lhs==rhs
        nonzero += int(bool(lhs))
    assert nonzero
    print("tensor contractions: 64 exact matches, nonzero:",nonzero)


moment_test()

