"""Construct quaternionic bases by tracing a nonsplit binary quadratic form.

Run with Python 3.10+. No numerical tolerances or external packages.
"""
from itertools import product
from math import gcd
from pathlib import Path
import sys

# Binary field polynomials, least significant bit is the constant.
MOD = {2:7, 3:11, 4:19, 5:37, 6:67, 7:131, 8:283}

def span(basis):
    out=[0]
    for b in basis:
        out.extend([v^b for v in out])
    return out

def independent(vectors):
    out=[]
    S={0}
    for v in vectors:
        if v not in S:
            out.append(v)
            S=S.union(v^s for s in S)
    return out

def parts(m):
    d=1<<m
    n=m+1
    q=2*d
    F=range(q)
    def mul(x,y):
        out=0
        while y:
            if y&1:
                out^=x
            y>>=1
            x<<=1
            if x>=q:
                x^=MOD[n]
        return out

    def tr(x):
        t=0
        for _ in range(n):
            t^=x
            x=mul(x,x)
        assert t in (0,1)
        return t

    for x in range(1,q):
        assert len({mul(x,y) for y in F})==q
    delta=next(x for x in F if tr(x))
    E=[delta]+independent(x for x in F if not tr(x))
    assert len(E)==n
    # y_i = Tr(E_i * y), so no explicit dual inversion is needed.
    X={x:i for i,x in enumerate(span(E))}
    Y={y:sum(tr(mul(e,y))<<i for i,e in enumerate(E)) for y in F}
    assert len(X)==len(set(Y.values()))==q
    def label(x,y):
        a,b=X[x],Y[y]
        return a//2,b//2,(a&1)+2*(b&1)
    def quadratic(x,y):
        return tr(mul(x,x)^mul(x,y)^mul(mul(delta,y),mul(delta,y)))
    def singular(t):
        a,b,h=t
        return (a&b).bit_count()%2==int(h!=0)
    for x,y in product(F,repeat=2):
        assert (not quadratic(x,y))==singular(label(x,y))
    zero=(0,0,0)
    seen=set()
    blocks=[]
    for slope in [None,*F]:
        line=[(0,t) if slope is None else (t,mul(slope,t)) for t in F]
        L=sorted([label(x,y) for x,y in line if not quadratic(x,y)])
        assert len(L)==d and L[0]==zero
        assert seen.isdisjoint(L[1:])
        seen.update(L[1:])
        packed=[a+d*b+d*d*h for a,b,h in L]
        basis=independent(packed)
        assert len(basis)==m and sorted(span(basis))==sorted(packed)
        blocks.append([(w%d,(w//d)%d,w//(d*d)) for w in basis])
    assert len(seen)==(2*d+1)*(d-1)
    print('dimension',d,'delta',delta,'singular blocks',len(blocks),
          'covered nonzero labels',len(seen))
    return blocks

# Left multiplication by 1, i, j, k in real components.
def left(h,v):
    w,x,y,z=v
    return ((w,x,y,z),(-x,w,-z,y),(-y,z,w,-x),(-z,-y,x,w))[h]

def apply(v,g,sign):
    a,b,h=g
    out=[None]*len(v)
    for x,row in enumerate(v):
        s=sign*(-1)**((b&x).bit_count()%2)
        out[x^a]=[u+s*t for u,t in zip(v[x^a],left(h,row))]
    return out

def rays(m):
    d=1<<m
    for L in parts(m):
        for signs in product((1,-1),repeat=m):
            for x in range(d):
                v=[[int(k==x),0,0,0] for k in range(d)]
                for g,s in zip(L,signs):
                    v=apply(v,g,s)
                w=[t for row in v for t in row]
                scale=gcd(*w)
                if scale:
                    yield [u//scale for u in w]
                    break
            else:
                raise AssertionError('zero projection')

if __name__=='__main__':
    if len(sys.argv)==1:
        for m in range(1,8):
            parts(m)
    else:
        m=int(sys.argv[1])
        data=''.join(' '.join(map(str,v))+'\n' for v in rays(m))
        Path(sys.argv[2]).write_text(data,encoding='ascii')

