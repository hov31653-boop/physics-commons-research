"""Exact arithmetic checks for PC-6940 at k=2^n-2. Python 3.10+."""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import combinations


def secular(n, x):
    return sum(Q(comb(n-1, j), 1) / (2*j-x) for j in range(1, n)) - 1/x


def polynomial(m, l):
    # Coefficients of f_l in increasing powers of t^2.
    p, q = (m+l)//2, (m-l)//2
    return [(-1)**j * sum((-1)**i * comb(q, i) * comb(p, 2*j-i)
                          for i in range(2*j+1))
            for j in range(m//2+1)]


def finite(n):
    d, m = 2**n, 2*n+1
    lo, hi = Q(0), Q(2)
    for _ in range(60):
        mid = (lo+hi)/2
        if secular(n, mid) < 0:
            lo = mid
        else:
            hi = mid
    assert secular(n, lo) <= 0 <= secular(n, hi)
    f = {l: polynomial(m, l) for l in range(-m, m+1) if l % 4 == 1}
    assert [3*a+b for a, b in zip(f[1], f[-3])] == [
        4*comb(n-1, j) for j in range(n+1)]
    margins, bounds = [], {}
    for l, row in f.items():
        b = 1 if l % 8 == 1 else -3
        sign = 1 if b == 1 else -1
        assert sum(row) == sign*d
        if l == b:
            continue
        upper = Q(0)
        for j in range(1, n+1):
            c = row[j]-f[b][j]
            upper += c/(2*j-(hi if c > 0 else lo))
        margins.append(sign*(l-b) - upper*Q(m*m, 2*d))
        bounds[l] = upper*Q(m*m, 2*d)
    if n > 5:
        extension(n, bounds)
        return
    assert min(margins) > 0
    print(f"n={n}: {len(margins)} nontrivial frequency inequalities, "
          f"minimum margin > {int(min(margins)*1000)-1}/1000")


def exp_lower(x, terms):
    return sum(Q(x)**i/factorial(i) for i in range(terms+1))


def extension(n, bounds):
    p, q, ws, wa, rs, ra = {
        6: (1, 1, 0, 4, 0, 4),
        7: (1, Q(9, 8), 8, 4, 2, 28),
        8: (Q(9, 10), Q(63, 50), 10, 5, 4, 52),
    }[n]
    loss = {l: p*(l-1)-a for l,a in bounds.items() if l % 8 == 1}
    assert min(loss.values()) >= 0
    weights = {13: (ws, wa)}
    if n == 8:
        weights[-11] = (Q(1, 5), Q(1, 5))
    for l, a in bounds.items():
        if l % 8 == 1:
            continue
        h = (a+q*(l+3))/3
        if h <= 0:
            continue
        s, t = weights[l]
        assert t >= h
        if -2-l in loss:
            b = loss[-2-l]
            assert b > h and s*(b-h) >= h*b
        else:
            assert n == 6 and l == 13
    cost = Q(3, 2)*(Q(ws*rs+wa*ra, 2**n) + (Q(1, 5) if n == 8 else 0))
    assert cost < p+q
    print(f"n={n}: transfer and slope checks passed, cost {cost} < {p+q}")


def triples():
    sets = [set(t) for t in combinations(range(1, 18), 3)]
    v = [(int(1 in a)-int(2 in a))*(int(3 in a)-int(4 in a)) for a in sets]
    assert any(v) and 1+Q(273, 23) < 13
    for a, x in zip(sets, v):
        row = [y for b, y in zip(sets, v) if len(a & b) == 1]
        assert len(row) == 273 and sum(row) == -23*x
    print("All 680 triple rows checked at eigenvalue -23.")


def uniform():
    # Conservative endpoints. All rational envelopes below decrease for m>=10001.
    m, n = 10000, 5000
    rt = Q("1.415")
    assert rt**2 > 2 and (12*rt) < 17
    assert 2*(n-1)*(2*n+1) < 2**(n-1)
    assert 17*Q(1, 2*70)+Q(83, m) < Q(".13") and 70**2 < n
    assert Q(m+3, 8*m)+Q(3, m*m) <= Q(1, 6)
    for j, bound in [(2, Q("1.004")), (3, Q("1.007"))]:
        v = (1 + Q((m+3)*(j+2)*(j+1), m*m)*Q(6, 5)**(j+3)
             + Q(3*(j+1), m*m)*Q(6, 5)**(j+2))
        assert v < bound
    assert exp_lower(m//8, 2)*1000 < exp_lower(m//8, 6)
    assert Q(".999")-6*rt*Q("1.004")/m > Q(".998")
    y = Q(1, 8)
    assert 1-y*y/2+y-y**3/6 > Q("1.1")
    assert 6*m**3*Q(10, 11)**m < Q(".0001")
    assert Q(m+1, m)**3*Q(10, 11) < 1
    assert exp_lower(11, 20) > 40004
    root = Q(".06634")
    assert root**2 > Q(44, m)
    error = rt*Q("1.007")*(Q(12, m)+root)+Q(".0001")
    assert error < Q(".097")
    a, b = Q("1.004")+Q(".097"), Q(".999")-Q(".097")
    assert 3*b > a
    cost = a*b/(3*b-a)*Q("1.5")*Q("2.13")
    assert cost < 2*Q(".998")
    print("Uniform relative remainder envelope =", error)
    print("Variance cost =", cost, "<", 2*Q(".998"))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    for n in range(3, 9):
        finite(n)
    triples()
    uniform()
