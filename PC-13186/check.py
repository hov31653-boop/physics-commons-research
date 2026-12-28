"""Arisue and Fujiwara, hep-lat/0209002, Table I, even powers 2 through 46."""
from fractions import Fraction
from math import factorial
p=1000000007
data="0 3 22 375/2 1980 24044 319170 18059031/4 201010408/3 5162283633/5 16397040750 266958797382 4437596650548 525549581866326/7 6448284363491202/5 179577198475709847/8 395251648062268272 21093662188820520521/3 126225408651399082182 4569217533196761997785/2 291591287110968623857940/7 8410722262379235048686604/11 14120314204713719766888210".split()
assert len(data)==23
def residue(q):
    return q.numerator*pow(q.denominator,-1,p)%p
a={2*i:residue(Fraction(v)) for i,v in enumerate(data,1)}
def rank(cols):
    piv={}
    for col in cols:
        for i in range(len(col)):
            v=col[i]  # use the column after all previous reductions
            if not v: continue
            if i not in piv:
                inv=pow(v,-1,p)
                piv[i]=[x*inv%p for x in col]
                break
            col=[(x-v*y)%p for x,y in zip(col,piv[i])]
    return len(piv)
def test(r,d,N):
    # first unknown term has degree N+2 (parity)
    rows=N+2-r
    if (r+1)*(d+1)>rows: return False
    for parity in (0,1):
        cols=[]
        for k in range(r+1):
            for j in range(d+1):
                if (j-k)%2!=parity: continue
                col=[]
                for n in range(parity,rows,2):
                    i=n+k-j
                    col.append(0 if i<k else a.get(i,0)*factorial(i)//factorial(i-k)%p)
                cols.append(col)
        if rank(cols)!=len(cols): return False
    return True
if __name__ == "__main__":
    for N in [26,38,46]:
        pairs=[(r,d) for r in range(1,N+2) for d in range(N+2) if test(r,d,N)]
        maximal=[(r,d) for r,d in pairs if (r+1,d) not in pairs and (r,d+1) not in pairs]
        print("Full finite test", N, maximal)
    boundary=[(r,d) for r,d in maximal if r>=3 and d>=2]
    if boundary != [(3,10),(4,7),(5,6),(6,5),(7,4),(8,3),(11,2)]:
        raise ArithmeticError("unexpected boundary")
    print("Restrict to actual order >= 3 and actual degree >= 2")
    print("Boundary", boundary)
    print("Distinct order-degree pairs", sum(r>=3 and d>=2 for r,d in pairs))
