"""PC-5142. Build the exchange-odd component and certify four modular ranks.
Requires Python 3.10+ and NumPy. No network or input data required.
"""
import os
from itertools import combinations_with_replacement as multisets

os.environ["OPENBLAS_NUM_THREADS"] = "3"
import numpy as np

p = 19
w = 2+4j
c = 1+6j


def require(ok):
    if not ok:
        raise ArithmeticError("verification failed")


def red(z):
    # Small Gaussian integers only. No transcendental functions.
    require(z.real == int(z.real) and z.imag == int(z.imag))
    return int(z.real) % p + 1j * (int(z.imag) % p)


def generators(a):
    # In each two-dimensional block use x=L.T u and y=M.T u.
    L = [1, 1j]
    M = [c, -1j*c]
    pairs = []
    t = a
    for k in range(5):
        t2 = red(t*t)
        t3, t4 = red(t2*t), red(t2*t2)
        P = red(1+t+t2+1j*t3-1j*t4)
        Q = red(1+1j*t-1j*t2-t3+1j*t4)
        require(red(P*P.conjugate()+Q*Q.conjugate()) == 10)
        pairs.append([red(P.conjugate()*x+Q*y) for x,y in zip(L,M)])
        if k:
            # Skew generator, so equal multipliers are allowed.
            yield 0, True, [(k+5,k,1), (k,k+5,-1), (5,0,-1), (0,5,1)]
        # Divide the symmetric cross constraint by i*c.
        row = []
        for u in (0,1):
            for v in (0,1):
                b = P.conjugate()*Q.conjugate()*L[u]*L[v] + P*Q*M[u]*M[v]
                z = red(b*(1j*c.conjugate()))
                require(z.imag == 0)
                row.append((k+u*5,k+v*5,int(z.real)))
        yield 0, False, row
        t = red(t*w)
    for B in ([L]*5, pairs):
        for d in (0,1,2):
            re, im = [], []
            for k in range(5):
                l = (k-d) % 5
                for u in (0,1):
                    for v in (0,1):
                        z = red(B[k][u]*B[l][v].conjugate())
                        re.append((k+u*5,l+v*5,int(z.real)))
                        im.append((k+u*5,l+v*5,int(z.imag)))
            yield d, False, re
            if d:
                yield d, False, im


def matrix(a):
    triples = list(multisets(range(10),3))
    pairs = list(multisets(range(10),2))
    columns = [(x,y) for x in triples for y in triples
               if x < y and (sum(x)-sum(y)) % 5 == 0]
    require(len(columns) == 4730)
    index = {xy:j for j,xy in enumerate(columns)}
    A = np.zeros((8085,len(index)), dtype=np.float64)
    j = 0
    for d,skew,terms in generators(a):
        for m in pairs:
            for n in pairs:
                if (sum(m)-sum(n)+d) % 5:
                    continue
                if d == 0 and (m > n or (m == n and not skew)):
                    continue
                for u,v,h in terms:
                    x = tuple(sorted(m+(u,)))
                    y = tuple(sorted(n+(v,)))
                    if x < y:
                        A[j,index[x,y]] += h
                    if x > y:
                        A[j,index[y,x]] -= h
                j += 1
    require(j == len(A))
    A %= p
    return A


def rank(A, modulus, block=96):
    """Modular elimination. The only dense products have inner size <= block."""
    require(block <= 96 and modulus <= 41 and A.dtype == np.float64)
    r = 0
    for st in range(0,A.shape[1],block):
        en = min(A.shape[1],st+block)
        start = r
        panel = A[:,st:en].copy()
        pivots = []
        for j in range(en-st):
            cand = np.flatnonzero(panel[r:,j])
            if not len(cand):
                continue
            q = r+cand[0]
            if q != r:
                A[[r,q]] = A[[q,r]]
                panel[[r,q]] = panel[[q,r]]
            panel[r] = panel[r]*pow(int(panel[r,j]),-1,modulus) % modulus
            rows = np.flatnonzero(panel[r+1:,j])+r+1
            if len(rows):
                V = panel[rows]-panel[rows,j,None]*panel[r]
                panel[rows] = V-np.floor(V/modulus)*modulus
            pivots.append(st+j)
            r += 1
        if r == start:
            continue
        # Invert the selected uneliminated minor, preserving pivot order.
        size = r-start
        D = np.concatenate((A[start:r,pivots],np.eye(size)),axis=1)
        for j in range(size):
            D[j] = D[j]*pow(int(D[j,j]),-1,modulus) % modulus
            tmp = D[j].copy()
            D = (D-D[:,j,None]*D[j]) % modulus
            D[j] = tmp
        inv = D[:,size:]
        require(np.array_equal((inv @ A[start:r,pivots]) % modulus, np.eye(size)))
        if en < A.shape[1]:
            B = (inv @ A[start:r,en:]) % modulus
            Z = A[r:,en:]
            Z -= A[r:,pivots] @ B
            for q in range(0,len(Z),96):
                W = Z[q:q+96]
                W -= np.floor(W/modulus)*modulus
    return r


def degree_bound(shift):
    """Bound each original row after scaling both second components by a^shift.

    Enumerate possible exponents before cancellation. Monomial multipliers
    contribute the same power to the two terms of the skew projection.
    """
    pos = set(range(5))                 # P and Q
    neg = {-k for k in pos}           # R and S
    def product_support(x, y):
        return {a+b for a in x for b in y}

    one = {shift}
    second = product_support(pos, one)
    supports = {
        "N": one,
        "C": product_support(neg, neg) | product_support(second, second),
        "U": one,
        "V": product_support(neg | second, neg | second),
    }
    pairs = list(multisets(range(10), 2))
    counts = dict.fromkeys(supports, 0)
    total = 0
    for name, exps in supports.items():
        ds = [0]*4 if name == "N" else [0]*5 if name == "C" else range(5)
        for d in ds:
            for m in pairs:
                for n in pairs:
                    if (sum(m)-sum(n)+d) % 5:
                        continue
                    if d == 0 and (m > n or (m == n and name != "N")):
                        continue
                    offset = shift * sum(j >= 5 for j in m+n)
                    low, high = min(exps)+offset, max(exps)+offset
                    counts[name] += 1
                    total += high-low
        print(name, "rows", counts[name], "generator range",
              (min(exps), max(exps)), "width <=", max(exps)-min(exps))
    require(counts == {"N":1320, "C":1375, "U":2695, "V":2695})
    return total


if __name__ == "__main__":
    require(red(c*c.conjugate()) == p-1 and red(w*w*w*w*w) == 1 and w != 1)
    print("F_19[i], w = 2 + 4i, c = 1 + 6i")
    for a,label in zip((1,-1,1j,-1j),("1","-1","i","-i")):
        A = matrix(a)
        r = rank(A,p)
        print("a =",label,"shape",A.shape,"rank",r,flush=True)
        require(r == 4730)
        del A
    # Check pivot skipping, row swaps and block updates.
    control = np.array([[0,1,1,0],[0,0,1,2],[0,1,2,2]],dtype=np.float64)
    require(rank(control,p,2) == 2)
    print("Singular control passed.")
    print("Before scaling")
    unscaled = degree_bound(0)
    require(unscaled == 65120)
    print("Unscaled degree bound", unscaled)
    print("After scaling both second components by a^-4")
    scaled = degree_bound(-4)
    require(scaled == 32560)
    print("Degree bound", scaled)

