"""Rational dual checks for n=9 through 12. No solver required."""
from pathlib import Path
import json
from fractions import Fraction as Q
from math import comb


def polynomial(m, l):
    # Exact even coefficients by the Krawtchouk recurrence.
    f = [1, l]
    for r in range(1, m-1):
        x = l*f[-1]-(m-r+1)*f[-2]
        assert x % (r+1) == 0
        f.append(x//(r+1))
    return [(-1)**i*x for i,x in enumerate(f[::2])]


def weights(n, L, p, q, polys, amin):
    d, m = 2**n, 2*n+1
    lo, hi = Q(0), Q(2)
    for _ in range(60):
        a = (lo+hi)/2
        if sum(comb(n-1,j)/(2*j-a) for j in range(1,n)) < 1/a:
            lo = a
        else:
            hi = a
    top = {}
    for l in L:
        ref = 1 if l % 8 == 1 else -3
        diff = [x-y for x,y in zip(polys[l], polys[ref])]
        top[l] = Q(m*m,2*d)*sum(c/(2*j-(hi if c>0 else lo))
                                 for j,c in enumerate(diff) if j)
    R = {l:p*(l-1)-top[l] for l in L if l%8 == 1}
    assert min(R.values()) >= 0
    W = dict.fromkeys(L, Q(0))
    for l in L:
        if l%8 == 1:
            continue
        h = (top[l]+q*(l+3))/3
        if h <= 0:
            continue
        u, v = -2-l, 2-l
        if u in R:
            assert R[u] > h and not W[u]
            W[u] = h*R[u]/(R[u]-(1-amin)*h)
        if v in W:
            assert not W[v]
            W[v] = h
    return [W[l] for l in L]


def check(n, record, case=None):
    pi, qi, multipliers = record
    scale = 100 if case is None else 1000
    p, q = Q(pi,scale), Q(qi,scale)
    if case is not None:
        blo,bhi,tlo,thi = case
    m, N = 2*n+1, n+1
    L = [l for l in range(-m,m+1) if l%4 == 1]
    polys = {l:polynomial(m,l) for l in L}
    W = weights(n, L, p, q, polys, 0 if case is None else blo*tlo)
    s = [1 if l%8 == 1 else -1 for l in L]
    z = [0]*N
    one = [1]*N
    def neg(a):
        return [-v for v in a]
    def swap(a):
        return [x*y for x,y in zip(a,s)]
    rows = []
    def row(y, g, t, rhs=0):
        rows.append((y+g+t,rhs))
    for group in range(9):
        for j in range(N):
            a = [polys[l][j] for l in L]
            scale = max(map(abs,a))
            a = [Q(v,scale) for v in a]
            c = swap(a)
            unit = [int(i==j) for i in range(N)]
            row(*[(a,neg(c),z), (neg(a),neg(c),z), (z,neg(a),z),
                  (c,z,neg(c)), (neg(c),z,neg(c)), (z,neg(a),a),
                  (z,neg(a),neg(a)), (neg(unit),z,neg(unit)),
                  (unit,z,[-2*x for x in unit])][group])
    row(one,z,z,1)
    row(neg(one),z,z,-1)
    row(z,one,z,2)
    row(z,s,z,1)
    row(z,neg(s),z,-1)
    row(z,one,neg(one))
    row(z,neg(one),one)
    row(z,[l*(1+v) for l,v in zip(L,s)],z,6)
    row(z,swap(L),z,3)
    row(z,z,s,1)
    row(z,z,swap(L),4)
    row(z,z,neg(swap(L)))
    if case is not None:
        row(s,z,z)
        row(neg(L),z,z,2)
        for sign in (1,-1):
            for j in range(N):
                a = [polys[l][j] for l in L]
                scale = max(map(abs,a))
                a = [sign*Q(v,scale) for v in a]
                row(a,[sign*x*(Q(1,2)-t) for x,t in zip(a,s)],[-x/2 for x in a])
        maxb = min(1,bhi*(1-2*tlo))
        cap = thi
        if maxb < 1:
            cap = min(cap,(1-3*tlo)**2*bhi/(4*(1-maxb)))
        row(neg(s),z,z,cap)
        row(swap(L),z,z,4)
        row(neg(L),z,z,1+maxb)
    deficit = W+z+z
    cost = Q(0)
    for idx, numerator in multipliers.items():
        coef = Q(numerator,10**6 if case is None else 10**7)
        assert coef >= 0
        terms, rhs = rows[int(idx)]
        cost += coef*rhs
        deficit = [x-coef*y for x,y in zip(deficit,terms)]
    # Correct every rounding residual by bounds on the three masses.
    for i,mass in enumerate((1,2,2)):
        cost += mass*max(0,max(deficit[i*N:(i+1)*N]))
    budget = min(p+q,4*q/3)
    if case is not None:
        budget = min(p+q-(3*p-q)*t for t in (tlo,thi))
    assert cost < budget
    print(f"n={n}: cost / budget < {(cost*10000)//budget+1}/10000")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required.")
    data = json.loads(Path(__file__).with_name("multipliers.json").read_text())
    for n in (9,10,11):
        check(n,data[str(n)])
    cut = Q(29,100)
    cases = [(0,3,0,cut),(0,Q(1,2),cut,Q(1,3)),
             (Q(1,2),Q(3,2),cut,Q(1,3)),(Q(3,2),3,cut,Q(1,3))]
    assert len(data["12"]) == len(cases)
    for case, record in zip(cases,data["12"]):
        check(12,record,case)
