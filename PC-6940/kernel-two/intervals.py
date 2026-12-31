"""Exact checks for the interval-dependent rescaling of the transfer."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb, isqrt
import json
import runpy

here = Path(__file__).parent
previous = runpy.run_path(str(here/'tilt.py'))
polynomial = runpy.run_path(str(here/'small_dual.py'))['polynomial']
scale = 10**16


def upper(x):
    return Q(-((-x*scale)//1),scale)


def lower(x):
    return -upper(-x)


def root(x):
    assert x >= 0
    return Q(isqrt((x*scale**2)//1)+1,scale)


def integrated(n, freq):
    m = 2*n+1
    lo, hi = Q(0), Q(2)
    for _ in range(120):
        mid = (lo+hi)/2
        if sum(comb(n-1,j)/(2*j-mid) for j in range(1,n)) < 1/mid:
            lo = mid
        else:
            hi = mid
    rows = {x:polynomial(m,x) for x in freq}
    out = {}
    for x in freq:
        ref = 1 if x%8 == 1 else -3
        diff = [a-b for a,b in zip(rows[x],rows[ref])]
        total = sum(upper(c/(2*j-(hi if c>0 else lo))) for j,c in enumerate(diff) if j)
        out[x] = upper(Q(m*m,2**(n+1))*total)
    return out


def hyperbolic(n, freq, r):
    assert r > 1
    c = (r*r+r**(-2))/2
    den = 2*c**n*root(c)
    return {x:lower((r**x+r**(-x))/den) for x in freq}


def check(n, freq, D, rows, data):
    m = 2*n+1
    i,j,params,raw = data
    lo,hi = Q(i,1000),Q(j,1000)
    assert 0 <= lo < hi <= 1
    gamma,t,p0,q0,r,f,u = [Q(a,10**9) for a in params]
    p,q = 1+p0/m,1+q0/m
    assert min(p,q)>0 and min(gamma,f,u)>=0 and u*hi <= 1 and 0 <= t < 1
    tail = hyperbolic(n,freq,r)
    L,W = {},dict.fromkeys(freq,Q(0))
    for x in freq:
        if x%8 == 1:
            L[x] = p*(x-1)-D[x]-gamma*f*(x-1)**2/m*(1-tail[x]/(2*(m+1)))
            assert L[x] >= 0
    for x in freq:
        if x%8 == 1:
            continue
        h = (D[x]+q*(x+3)+gamma*(x+3)**2/m*(1-tail[x]/(2*(m+1))))/3
        if h <= 0:
            continue
        y,v = -2-x,2-x
        assert y in L and v in W and not W[y] and not W[v]
        if t:
            assert min(L[y],L[2-y],L[-2-v])>0
            C = max(L[y]/L[2-y],L[2-y]/L[y])
            h2 = (2+C+1/C)/4
            K = min(1+t*t*C,(1-lo)*(1+2*t*root(hi*h2)+t*t*hi*C))
            if t*t*C < 1:
                K = min(K,1+t*t*h2/(1-t*t*C))
            K = max(K,1)
            alt = L[-2-v]/(t*t)
            assert alt>h
            W[v] = upper(h*alt/(alt-h))
        else:
            K = 1-lo
            W[v] = h
        sym = L[y]/(K*(1-u*lo)**2)
        assert sym>h
        W[y] = upper(h*sym/(sym-h))
    coeff = [Q(c,10**11) for c in raw]
    assert len(coeff)==14 and min(coeff)>=0
    theta = 1+Q(3*(m-3)*(m-4),2*(2*m-11))
    if n < 50:
        width = Q(11*n,5)
        assert width > 6
        second = m+2*(n+root(2*(3*width+6*n*n/width)))/(1-6/width)
    else:
        second = previous['refined_second'](n)
    cap = [3,second/m,18*theta/m]+[2]*6+[0,4,4,3,18*theta/m]
    slack = max(W[x]-sum(a*b for a,b in zip(coeff,rows[x])) for x in freq)
    E = slack+sum(a*b for a,b in zip(coeff,cap))
    G = E*((1-u*hi)**2*t*(2-t)-u*u*hi)-coeff[9]*(t*t+hi*(u*u+2*u*t))
    assert E>=0 and G>=0
    ratio = max((E-G*max(0,3*z-hi))/(p+q-(3*p-q)*z) for z in (Q(0),hi/3,Q(1,3)))
    assert ratio < 1,(n,i,j,float(ratio))
    return ratio


def verify(n, data):
    m = 2*n+1
    freq = [x for x in range(-m,m+1) if x%4==1]
    D = integrated(n, freq)
    hs = [hyperbolic(n,freq,Q(a,10000)) for a in data[0]]
    assert len(hs)==6
    rows = {}
    for x in freq:
        s = 1 if x%8==1 else -1
        g = Q(x**3-(3*m-2)*x,m)
        rows[x] = [x,Q(x*x,m),g]+[h[x] for h in hs]+[s,s*x,-s*x,-x,-g]
    last = 0
    for item in data[1]:
        assert last == item[0]
        last = item[1]
        yield check(n, freq, D, rows, item)
    assert last == 1000


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    records = [json.loads(s) for s in (here/'intervals.jsonl').read_text().splitlines()]
    assert [r[0] for r in records] == list(range(47,66))
    values = [(ratio,n) for n,*data in records for ratio in verify(n,data)]
    top,n = max(values)
    print(f"{len(values)} interval certificates for 47..65 passed. Worst ratio at n={n} below {(top*100000)//1+1}/100000.")
