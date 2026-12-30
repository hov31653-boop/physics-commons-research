"""Verify the shifted errors with exact rational arithmetic."""
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
import runpy
import json

here = Path(__file__).parent
base = runpy.run_path(str(here/'bridge.py'))
scale, err = base['SCALE'], base['ERR']


def exp_bounds(x):
    assert 0 <= x <= 20
    term = total = Q(1)
    for i in range(1, 81):
        term *= x/i
        total += term
    return total, total+term*x/81/(1-x/82)


def cosh_lower(y2):
    term = total = scale
    for i in range(1, 41):
        term = term*y2.numerator//(y2.denominator*2*i*(2*i-1))
        total += term
    return Q(total,scale)


def root_up(a):
    return Q(isqrt((a*10**12)//1)+1,10**6)


def refined_second(n):
    widths = (Q(9,5),Q(29,10),Q(37,10))
    final = []
    for i, c in enumerate(widths):
        z = root_up(n*c)
        for u in widths[i+1:]:
            z = root_up(z*z+4*(n+z)/u)
        final.append(z)
    return 4*n+1+2*(sum(6/c for c in widths)+root_up(2*sum(z*z for z in final)))


def test(n, threshold, profile, small):
    m = 2*n+1
    data = base['differences'](m)
    assert m*m*(1+Q(scale*(2*m+16*m**3),2**n)) < err
    k, t, p0, q0 = [Q(a,100) for a in profile[:4]]
    assert (small and 0 < t < 1) or (not small and t == 0)
    p, q = 1+p0/m, 1+q0/m
    if n < 80:
        # cosh(2 log r)^(m/2) enclosed above by rational arithmetic.
        base_r = Q(67,50)
        b2 = (base_r**2+base_r**(-2))/2
        norm = b2**n*Q(isqrt((b2*10**24)//1)+1,10**12)
    freq = list(range(1-4*((m+1)//4),m+1,4))
    assert len(freq) == n+1
    R, W = {}, dict.fromkeys(freq,Q(0))
    for sym in (True, False):
        tail, central = Q(0), {}
        first = m
        for x in freq:
            if (x%8 == 1) != sym:
                continue
            b = 1 if sym else -3
            if x == b:
                continue
            value = Q(data[abs(x)//2]-data[abs(b)//2]+err,scale)
            res = value-(p if sym else -q)*(x-b)
            # Symmetric window has an additional five units of radius.
            if n < 80:
                divisor = 2000 if sym else 100
                g = (base_r**x+base_r**(-x))/(4*(m+1)*norm)
                central[x] = res+k*(1-g)*Q((x-b)**2,divisor*m)
            elif max(0,abs(x)-(5 if sym else 0))**2 > 4*k*m:
                first = min(first,abs(x))
                tail = max(tail,res*m/(x-b)**2)
            else:
                central[x] = res
        exponent = min(Q(20),sum(Q(m,4*j*(2*j-1))*Q(first,m)**(2*j) for j in range(1,19)))
        exponent = Q((exponent*10**12)//1,10**12)
        prob = 4*(m+1)/exp_bounds(max(k,exponent))[0]
        assert 0 < prob < 1
        for x,value in central.items():
            b = 1 if sym else -3
            r = value+tail*prob/(1-prob)*Q((x-b)**2,m)
            if sym:
                assert r <= 0
                R[x] = -r
                continue
            if r <= 0:
                continue
            h = r/3
            u, v = -2-x, 2-x
            assert u in freq and v in freq and W[u] == W[v] == 0
            if small:
                assert R[u] > 0 and R[2-u] > 0
                c = max(R[u]/R[2-u],R[2-u]/R[u])
                if n < 73 and t*t*c < 1:
                    c = min(c,(2+c+1/c)/(4*(1-t*t*c)))
                rs = R[u]/(1+t*t*c)
                ra = R[-2-v]/(t*t)
                assert ra > h
                W[v] = h*ra/(ra-h)
            else:
                rs = R[u]/(1-threshold)
                W[v] = h
            assert rs > h
            W[u] = h*rs/(rs-h)
    # A rational combination of moment bounds, with a uniform residual.
    coeff = [Q(a,10**9 if n >= 80 else 10**10) for a in profile[4]]
    assert len(coeff) == 14 and min(coeff) >= 0
    theta = 1+Q(3*(m-3)*(m-4),2*(2*m-11))
    B2 = 2*m+Q(37,4)*Q(isqrt(n*10**6)+1,1000)+27
    if n <= 68:
        B2 = refined_second(n)
    cap = [3,B2/m,24*theta/m]+[2]*6+[0,4,4,3,24*theta/m]
    hyper = [(i,Q(i*i,4),exp_bounds(Q(i*i,4))[1])
             for i in range(2,8) if coeff[i+1]]
    residual = []
    for x in freq:
        s = 1 if x%8 == 1 else -1
        f = [x,Q(x*x,m),Q(x**3-(3*m-2)*x,m)]
        row = f+[0]*6+[s,s*x,-s*x,-x,-f[2]]
        for i,h2,upper in hyper:
            row[i+1] = cosh_lower(h2*x*x/m)/upper
        residual.append(W[x]-sum(a*b for a,b in zip(coeff,row)))
    cost = max(residual)+sum(a*b for a,b in zip(coeff,cap))
    if small:
        gain = cost*t*(2-t)-coeff[9]*t*t
        assert gain >= 0
        ratio = max((cost-gain*max(0,3*z-threshold))/(p+q-(3*p-q)*z)
                    for z in (Q(0),threshold/3,Q(1,3)))
    else:
        ratio = cost/min(p+q,4*q/3)
    assert ratio < 1, (n,small,float(ratio))
    return ratio


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    records = [json.loads(line) for line in (here/'tilt.jsonl').read_text().splitlines()]
    assert [row[0] for row in records] == list(range(66,180))
    values = []
    for n, raw, left, right in records:
        threshold = Q(raw,100)
        assert 0 < threshold < 1
        values.extend((test(n,threshold,r,side),n) for r,side in ((left,True),(right,False)))
    top, n = max(values)
    print(f"{len(values)} certificates for 66..179 passed. Worst ratio at n={n} below {(top*100000)//1+1}/100000.")
