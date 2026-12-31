"""Exact verification of the Rademacher concentration lemma. Python 3.10+."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path
from functools import lru_cache
import json
from math import factorial

UNIT = 10**30
DEN = 10**9
GRID = 5000
PI_LO = Q(314,100)


def cosine_sq(x):
    """Integer approximation to UNIT*cos(sqrt(x)), error less than 100."""
    assert 0 <= x <= 49
    term = total = UNIT
    for j in range(1,51):
        term = term*x.numerator//(x.denominator*(2*j-1)*2*j)
        total += (-1)**j*term
    return total


def check_rounding():
    # Each lost unit in a Taylor term can propagate into later terms.
    errors = []
    for j in range(1,51):
        errors.append(1+Q(49,(2*j-1)*2*j)*(errors[-1] if errors else 0))
    assert sum(errors)+Q(UNIT*49**51,factorial(102)) < 100


def check_functions(bank):
    # Recurrence for cos(i*j/(5*GRID)) as i varies, rounded down.
    end = 16*GRID
    assert (end+1)**2*202 < 10**15
    active = sorted({j for _,_,_,co in bank for j in co})
    table = {}
    for j in active:
        step = cosine_sq(Q(j*j,25*GRID*GRID))
        values = [UNIT,step]
        for _ in range(2,end+1):
            values.append(2*step*values[-1]//UNIT-values[-2])
        table[j] = values
    for a,b,c,co in bank:
        assert b>=0 and 0<c<4*DEN
        assert a+256*b >= sum(map(abs,co.values()))
        curvature = 50*(b+DEN)+sum(abs(v)*j*j for j,v in co.items())
        tol = sum(map(abs,co.values()))*10**15
        # Bound both g and g+x^2-c, with the same interpolation allowance.
        bias = min((a*UNIT+sum(v*table[j][i] for j,v in co.items())-tol)*GRID**2
                   + UNIT*(b*i*i+min(0,DEN*i*i-c*GRID**2))
                   for i in range(end+1))
        assert 200*bias >= UNIT*curvature,(a,bias)


def boxes():
    yield (),25,20
    for j in range(1,4):
        for p in combinations_with_replacement(range(10,26),j):
            for r in range(26):
                if sum((2*a-1)**2 for a in p)+max(0,2*r-1)**2>2500:
                    continue
                if sum((2*a+1)**2 for a in (*p,r))<2500:
                    continue
                if j==3 and (2*r+1)**2<=125:
                    continue
                yield p,r,20 if j<3 else min(25,2*p[0]+1)


@lru_cache(None)
def negative_exp(x):
    assert x>=0
    term = total = UNIT
    for j in range(1,65):
        term = term*x.numerator//(j*x.denominator)
        total += term
    return Q(UNIT,total)


def interval(p,r,b,j):
    norm2 = sum(a*a for a in p)+r*r
    t2 = Q(j*j,25)
    v = Q(r*r,norm2)
    u2 = v*t2*min(1,Q(b,max(1,2*r-1)))**2
    if not p:
        u2 = t2*Q(4,25)
    assert 4*u2 < 9*PI_LO**2
    z = Q(1) if u2 >= PI_LO**2 else max(Q(0),Q(100-cosine_sq(u2),UNIT))
    low,high = Q(0),negative_exp(v*t2/2)
    if z:
        for k in range(1,20):
            if v*t2 < Q(246*k,100):
                break
            val = z**k*negative_exp(max(Q(0),v*t2-k*u2)/2)
            if k%2:
                low = min(low,-val)
            else:
                high = max(high,val)
    for a in p:
        mid = cosine_sq(t2*Q(a*a,norm2))
        values = [x*Q(mid+e,UNIT) for x in (low,high) for e in (-100,100)]
        low,high = min(values),max(values)
    return low,high


def check_box(bank,p,r,b):
    cache = {}
    for idx,(a,d,c,co) in enumerate(bank):
        value = a+d+Q(DEN-3*c,4)
        for j,v in co.items():
            if j not in cache:
                cache[j] = interval(p,r,b,j)
            value += v*cache[j][v>0]
        rounding = Q(3*(len(p)+1),10000) if p else Q(0)
        gap = -value/DEN-rounding
        if gap>0:
            return idx,gap
    raise AssertionError((p,r,b))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    bank = []
    for row in json.loads(Path(__file__).with_name('functions.json').read_text()):
        assert len(row)==38 and all(type(x) is int for x in row)
        a,b,c,*weights = row
        bank.append((a,b,c,{i:v for i,v in enumerate(weights,1) if v}))
    check_rounding()
    check_functions(bank)
    print(f'{len(bank)} global majorants passed on [0,16] and the tail.')
    tests = [check_box(bank,*box) for box in boxes()]
    gap = min(q for _,q in tests)
    assert len(tests)==734 and gap>Q(61,10**6)
    print(f'{len(tests)} boxes passed. Minimum slack exceeds {(-((-gap*10**6)//1)-1)}/1000000.')
    K = Q(27,256)*Q(5,2)**3
    L = Q(1,16)*Q(5,2)**2
    assert 3*(Q(3,2)*K+3*(Q(3,2)*K*(1+Q(1,27))+L*(1+Q(1,9))/2)) < 40
    print('Local fourth-moment estimate passed.')
