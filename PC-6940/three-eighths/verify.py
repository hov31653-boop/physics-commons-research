"""Exact verification of the three-eighths lemma. Python 3.10+."""
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
import json
from math import factorial

UNIT = 10**30
DEN = 10**9
GRID = 2500
PI_LO = Q(314,100)


def cosine_sq(x):
    """Integer approximation to UNIT*cos(sqrt(x)), error less than 400."""
    assert 0 <= x <= 100
    term = total = UNIT
    for j in range(1,51):
        term = term*x.numerator//(x.denominator*(2*j-1)*2*j)
        total += (-1)**j*term
    return total


def check_rounding():
    # Each lost unit in a Taylor term can propagate into later terms.
    errors = []
    for j in range(1,51):
        errors.append(1+Q(100,(2*j-1)*2*j)*(errors[-1] if errors else 0))
    assert sum(errors)+Q(UNIT*100**51,factorial(102)) < 400



L0 = 48284271
S = 10**7
C0 = Q(17071067,S)


def check_functions(bank):
    end = 16*GRID
    assert (end+1)**2*802 < 10**15
    active = sorted({j for _,_,_,_,co in bank for j in co})
    table = {}
    for j in active:
        step = cosine_sq(Q(j*j,25*GRID*GRID))
        values = [UNIT,step]
        for _ in range(2,end+1):
            values.append(2*step*values[-1]//UNIT-values[-2])
        table[j] = values
    for h,a,b,c,co in bank:
        assert 16<=h<=27 and b>=11*DEN//10 and 0<=c<=8*DEN
        assert a+256*b+c >= sum(map(abs,co.values()))+DEN*(320+h)**2//400
        curvature = 50*(b+4*DEN)+sum(abs(v)*j*j for j,v in co.items())
        tol = sum(map(abs,co.values()))*10**15
        terms = [(v,table[j]) for j,v in co.items()]
        q = h*(GRID//20)
        scale = 2*L0*S
        for i in range(end+1):
            extra = max(0,2*S*q-L0*i)
            target = max(0, DEN*(scale*(q+i)**2+extra**2)-scale*c*GRID**2)
            g = (a*UNIT+sum(v*w[i] for v,w in terms)-tol)*GRID**2+UNIT*b*i*i
            assert 200*(scale*g-UNIT*target)>=scale*UNIT*curvature,(h,i)


def lo(t):
    return max(0,2*t-1)**2


def hi(t):
    return (2*t+1)**2


def children(p,old):
    for a in range((p[-1] if p else 25)+1):
        pp = p+(a,)
        for r in range(26):
            if sum(map(lo,pp))+lo(r)>2500 or sum(map(hi,pp))+hi(r)<2500:
                continue
            if lo(a)+lo(r)>hi(old) or hi(a)+hi(r)<lo(old):
                continue
            yield pp,r


def local(p,r,h):
    if len(p)!=3:
        return False
    a,b,d=p
    B=2*(a-b-1)
    return (B*40*1000>=415*(2*h+1)*50 and
            2*min(2*d-1,2*B-2*d-1)>=25 and hi(r)<=35 and h<=20)


@lru_cache(None)
def negative_exp(x):
    assert x>=0
    term = total = UNIT
    for j in range(1,65):
        term = term*x.numerator//(j*x.denominator)
        total += term
    return Q(UNIT,total)


@lru_cache(None)
def interval(p,r,j):
    b=2*p[-1]+1
    norm2 = sum(a*a for a in p)+r*r
    t2 = Q(j*j,25)
    v = Q(r*r,norm2)
    u2 = v*t2*min(1,Q(b,max(1,2*r-1)))**2
    if 4*u2 >= 9*PI_LO**2:
        return Q(-1),Q(1)
    z = Q(1) if u2 >= PI_LO**2 else max(Q(0),Q(400-cosine_sq(u2),UNIT))
    low,high = Q(0),negative_exp(v*t2/2)
    if z:
        for k in range(1,41):
            if v*t2 < Q(246*k,100):
                break
            val = z**k*negative_exp(max(Q(0),v*t2-k*u2)/2)
            if k%2:
                low = min(low,-val)
            else:
                high = max(high,val)
    for a in p:
        mid = cosine_sq(t2*Q(a*a,norm2))
        values = [x*Q(mid+e,UNIT) for x in (low,high) for e in (-400,400)]
        low,high = min(values),max(values)
    return low,high


def cover(bank,h):
    todo = list(children((),25))
    q = Q(h,20)
    accepted = [0]*3
    near = 0
    gaps = []
    while todo:
        p,r = todo.pop()
        j = len(p)
        if local(p,r,h):
            near += 1
            continue
        charge = Q(1003*(j+1),2500000)+Q(1,1600)
        best = None
        for t,a,b,c,co in bank:
            if h!=t:
                continue
            value = a+b+Q(3*c,4)
            for i,w in co.items():
                value += w*interval(p,r,i)[w>0]
            gap = C0*(1+q*q-charge)-value/DEN
            best = gap if best is None else max(best,gap)
        if best>Q(1,100000):
            accepted[j-1]+=1
            gaps.append(best)
        else:
            assert j<3,(h,p,r,float(best))
            todo.extend(children(p,r))
    return accepted,near,min(gaps)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    bank = []
    for row in json.loads(Path(__file__).with_name('functions.json').read_text()):
        assert len(row)==54 and all(type(x) is int for x in row)
        h,a,b,c,*weights = row
        bank.append((h,a,b,c,{i:v for i,v in enumerate(weights,1) if v}))
    assert GRID%20==0 and (L0-2*S)**2<8*S**2
    assert 2*(C0-1)**2<1 and C0>Q(17,10)
    check_rounding()
    check_functions(bank)
    print(f'{len(bank)} global majorants passed.',flush=True)
    results = [cover(bank,h) for h in range(16,28)]
    counts = [sum(x) for x in zip(*(row[0] for row in results))]
    assert counts == [600,441,752] and sum(row[1] for row in results)==160
    print('Certified boxes by retained dimension:',*counts)
    print('Boxes covered by local argument:',sum(row[1] for row in results))
    print('All nonlocal margins exceed 1/100000.')
    assert Q(3,8)*5*(Q(41,10)*Q(27,4)+1)*Q(14,1000)<C0-Q(3,4)
    print('Fourth-moment allowance passed.')
