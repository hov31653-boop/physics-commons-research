"""Exact dual verification for PC-6940, two-dimensional kernel, 13..46."""
from fractions import Fraction as Q
from math import comb, isqrt, lcm
from pathlib import Path
import json
import runpy

here = Path(__file__).parent
base = runpy.run_path(str(here/'intervals.py'))
SCALE = 10**15


def setup(n, bases):
    m = 2*n+1
    freq = [x for x in range(-m,m+1) if x%4 == 1]
    D = base['integrated'](n,freq)
    roots = [isqrt(comb(m,2*i)) for i in range(n+1)]
    den = lcm(*roots)
    F = {x:[v*(den//r) for v,r in zip(base['polynomial'](m,x),roots)]
         for x in freq}
    assert len(bases) == 6
    hs = [base['hyperbolic'](n,freq,Q(b,10000)) for b in bases]
    width = Q(11*n,5)
    M = m+2*(n+base['root'](2*(3*width+6*n*n/width)))/(1-6/width)
    theta = 1+Q(3*(m-3)*(m-4),2*(2*m-11))
    cap = [3,M/m,18*theta/m]+[2]*6+[0,4,4]
    return m,freq,D,den,F,hs,M,cap


def verify(data, certificate):
    m,freq,D,den,F,hs,M,cap = data
    N = len(freq)
    i,j,ti,ui,raw,prices = certificate
    assert all(type(v) is int and v>=0 for v in [i,j,ti,ui]+raw)
    lo,hi,t,u = [Q(v,1000) for v in (i,j,ti,ui)]
    assert 0 <= lo < hi <= 1 and 0 <= t < 1 and 0 <= u <= 1
    it = iter(raw)

    def take(k):
        return [next(it) for _ in range(k)]

    # Transpose times the proposed nonnegative multipliers, in SCALE units.
    p0,p1,p2,p3,p4,p5,p6,p7,p8 = take(9)
    cost = p0-p1
    sr,sa = p5-p6,p7-p8
    B = cost-p2+lo*p3-hi*p4+sr-sa
    A = 3*(p2-p3+p4-sr)-sa
    X = Q(p3-p4)
    groups = [(take(4),[take(3) for _ in freq]) for _ in range(2)]
    if lo >= Q(35,100):
        pv,pu = take(2)
        padded = [take(6) for _ in freq]
    norm = next(it)
    B -= norm
    X += norm*((1-u*hi)**2*t*(2-t)-u*u*hi)
    blocks = [take(N) for _ in range(10)]
    d = take(10)
    moments = take(12)
    extra = next(it)
    assert next(it,None) is None
    X -= moments[9]*(t*t+hi*(u*u+2*u*t))
    masscost = (2*d[0]+d[1]-d[2]+3*d[5]+3*d[6]+d[7]+4*d[8]
                +sum(v*w for v,w in zip(moments,cap))+extra*(M-2*m))

    # The two transfer parts use separate Cauchy inequalities.
    charge = dict.fromkeys(freq,Q(0))
    cy = charge.copy()
    alternating = [x for x in freq if x%8==5 and x!=-3]
    assert len(prices)==len(alternating)
    C = (1-lo)*(1-u*lo)**2
    for x,row in zip(alternating,prices):
        assert all(type(v) is int and v>=0 for v in row)
        beta = row[0]
        charge[x] += 3*beta
        y,v = -2-x,2-x
        parts = [[(charge,y,C),(charge,2-y,C*t*t*hi),(cy,y,1)],
                 [(None,None,t*t) if x==5 else (charge,-2-v,C*t*t*hi),(cy,v,1)]]
        entries = iter(row[1:])
        for part in parts:
            total = Q(0)
            for target,key,factor in part:
                if not factor or (target is not None and key not in target):
                    continue
                assert target is not charge or key not in (1,-3)
                val = next(entries)
                if beta:
                    assert val>0
                    total += Q(beta,val)
                if target is None:
                    X -= val*factor
                else:
                    target[key] -= val*factor
            assert total <= 1
        assert next(entries,None) is None

    def dot(x,w):
        return Q(sum(a*b for a,b in zip(F[x],w)),den)

    def pad(x):
        s = 1 if x%8==1 else -1
        g = dot(x,(-2*a-2*s*(b+c+3*d0+3*e+f)+f
                   for a,b,c,d0,e,f in padded))/4
        if s==1:
            return pu+g+dot(x,(v[3]-v[4] for v in padded))
        return pv+g+dot(x,(v[1]-v[2] for v in padded))

    if lo >= Q(35,100):
        pc = {x:pad(x) for x in freq}
        A += (pc[-3]-2*pv+3*(pc[1]-2*pu))/lo

    # Pay every positive shortfall using individual mass bounds.
    correction = Q(0)
    for k,x in enumerate(freq):
        s = 1 if x%8==1 else -1
        ref = 1 if s==1 else -3
        tail = 2*base['root'](Q((m+1)*comb(m,(m-x)//2),2**m))
        h = Q((x-ref)**2,m)
        value = cost*h + (sr if s==1 else sa)*(x-ref)+charge[x]
        if lo >= Q(35,100):
            value += pc[x]-pc[ref]+(pu if s==1 else pv)
        for side,((a,b,c,d0),terms) in enumerate(groups):
            g = a+s*(b-c)+d0*(x*(1+s)-1)+dot(x,(-r-s*(l+j0) for r,l,j0 in terms))
            correction += max(0,-g)*2*(m+1)*min(1,tail)
            if side==(s==-1):
                value += h*(-2*(m+1)*a-b+c-d0+dot(x,(l-j0 for _,l,j0 in terms)))
        if h:
            correction += max(0,SCALE*D[x]-value)*min(1,2*(m+1)*tail)/h

        a,b,c,f,g,r,w,point,k1,k2 = blocks
        y0 = dot(x,(a[l]-b[l]+s*(f[l]-g[l])+k1[l]-k2[l] for l in range(N)))
        g0 = dot(x,(-2*s*(a[l]+b[l])-2*(c[l]+r[l]+w[l])
                    +(1-2*s)*(k1[l]+k2[l]) for l in range(N)))/2
        t0 = dot(x,(-2*s*(f[l]+g[l])+2*(r[l]-w[l])-k1[l]+k2[l]
                    for l in range(N)))/2
        cubic = Q(x**3-(3*m-2)*x,m)
        features = [x,Q(x*x,m),cubic]+[z[x] for z in hs]+[s,s*x,-s*x]
        y0 += norm-masscost+cy[x]+point[k]+sum(v*z for v,z in zip(moments,features))
        g0 += d[0]+s*(d[1]-d[2])+d[3]-d[4]+d[5]*x*(1+s)+d[6]*s*x-extra*s*x*x
        t0 += -2*point[k]-d[3]+d[4]+d[7]*s+(d[8]-d[9])*x*s
        correction += (max(0,-y0)+2*max(0,-g0)+2*max(0,-t0))*min(1,2*tail)*2

    correction += max(0,-B)+max(0,-A)/3+max(0,-X)
    result = (cost+correction)/SCALE
    assert result < 0,(m,i,j,float(result),cost/SCALE,float(correction/SCALE))
    return result


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    records = [json.loads(line) for line in (here/'joint.jsonl').read_text().splitlines()]
    assert [row[0] for row in records]==list(range(13,47))
    results = []
    for n,bases,certificates in records:
        data = setup(n,bases)
        last = 0
        for row in certificates:
            assert row[0]==last
            results.append((verify(data,row),n))
            last = row[1]
        assert last==1000
    top,n = max(results)
    print(f"{len(results)} joint certificates for 13..46 passed. Largest normalized bound at n={n} below {(top*10**6)//1+1}/1000000.")
