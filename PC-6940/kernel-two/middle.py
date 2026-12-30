"""Exact transfer and moment bounds between the two direct finite ranges."""
from fractions import Fraction as Q
from math import isqrt, factorial
from pathlib import Path
import runpy

base = runpy.run_path(str(Path(__file__).with_name('bridge.py')))
S, err = base['SCALE'], base['ERR']


def lower_cosh(y2):
    # y2 >= 0. Downward rounding after every term.
    term = S
    total = S
    for i in range(1, 20):
        term = term*y2.numerator//(y2.denominator*2*i*(2*i-1))
        total += term
    return Q(total,S)


def check(n):
    m = 2*n+1
    v = base['differences'](m)
    freq = [x for x in range(-m,m+1) if x%4 == 1]
    p, q = Q(m+4,m), Q(m+6,m)
    loss, weight = {}, dict.fromkeys(freq,Q(0))
    for x in freq:
        sym = x%8 == 1
        b = 1 if sym else -3
        if x == b:
            continue
        upper = Q(v[abs(x)//2]-v[abs(b)//2]+err,S)
        res = upper - (p if sym else -q)*(x-b)
        level = Q((x-b)**2,m)
        if x*x > (68 if sym else 64)*m:
            assert res <= 2*level
        elif sym:
            loss[x] = -res-level/1000
            assert loss[x] >= 0
        else:
            weight[x] = (res+level/1000)/3
    W = dict.fromkeys(freq,Q(0))
    for l,h in weight.items():
        if h > 0:
            u, t = -2-l, 2-l
            assert loss[u] > h and t in W
            W[u] = loss[u]*h/(loss[u]-h)
            W[t] = h
    shortfall = []
    for x in freq:
        s = 1 if x%8 == 1 else -1
        C = lower_cosh(Q(9*x*x,4*m))
        poly = (Q(491,1000)*x*x + Q(24,19)*C + 4*s + Q(3,2)*s*x
                - Q(78,100)*x - Q(109,100*m)*(x**3-(3*m-2)*x))
        shortfall.append(m*W[x]-poly)
    theta = 1+Q(3*(m-3)*(m-4),2*(2*m-11))
    B = 2*m+Q(37,4)*Q(isqrt(n*10**6)+1,1000)+27
    bound = (max(shortfall)+Q(491,1000)*B+24+6+Q(78,100)*3
             +Q(109,100*m)*24*theta)
    assert bound < 4*q*m/3, n
    return bound/(4*q*m/3)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    assert S*(2*640**2 + 16*640**4) < 2**180
    assert 4*640*2001 < sum(Q(16**j,factorial(j)) for j in range(50))
    t = Q(9,4)
    assert sum(t**j/factorial(j) for j in range(20))+t**20/factorial(20)/(1-t/21) < Q(19,2)
    worst, n = max((check(n),n) for n in range(180,320))
    print(f"All 140 sizes n=180..319 passed. Worst ratio at n={n} below {(worst*100000)//1+1}/100000.")
