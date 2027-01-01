"""Exact checks at n=7, k=125. Python 3.10+."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path
import runpy

base = runpy.run_path(str(Path(__file__).resolve().parents[1]/'verify.py'))


def psd(M):
    """Symmetric fraction-free elimination, skipping zero rows only for PSD."""
    n=len(M)
    prev=1
    for k in range(n):
        pivot=M[k][k]
        if pivot<0 or (pivot==0 and (any(M[k][k:]))):
            return False
        if not pivot:
            continue
        for i in range(k+1,n):
            for j in range(i,n):
                t=pivot*M[i][j]-M[k][i]*M[k][j]
                M[i][j],r=divmod(t,prev)
                assert r==0
        prev=pivot
    return True


def exterior():
    table=[list(base['pauli'](a,7)) for a in range(128)]
    def partner(a):
        phase=0
        for j in range(14,0,-2):
            a,b=table[a][j]
            phase+=b
        assert phase%2
        return a,(-1)**(phase//2)
    J=[partner(a) for a in range(128)]  # remove one global i
    forms=defaultdict(list)
    for r in (1,2):
        for A in combinations(range(15),r):
            for b in range(128):
                f,p=b,0
                for j in reversed(A):
                    f,q=table[f][j]
                    p+=q
                a,z=J[f]
                assert J[a]==(f,z)
                assert p%2==sum(j>0 and j%2==0 for j in A)%2
                forms[a,b].append((A,z*(-1)**(p//2)))
    for (a,b),row in forms.items():
        assert forms[b,a]==[(A,-z) for A,z in row]
    count=0
    for h in range(2,8):
        ts=[t for t in combinations(range(1<<h),3)
            if sum(a.bit_count() for a in t)==h and t[0]|t[1]|t[2]==(1<<h)-1]
        size=len(ts)
        count+=size*comb(7,h)*128
        rows=defaultdict(dict)
        g={}
        for t in ts:
            g[t]=base['grouped'](t,7)
            assert g[t]==base['direct'](t,table)
            g[t][t]=g[t].get(t,0)+5
            for i in range(3):
                a,b=t[(i+1)%3],t[(i+2)%3]
                for A,z in forms[a,b]:
                    rows[A,t[i]][t]=z
        M={t:defaultdict(int) for t in ts}
        diff={t:defaultdict(int) for t in ts}
        for t,col in g.items():
            for v,z in col.items():
                assert g[v][t]==z
                M[t][v]+=1000*z
                diff[t][v]-=14*z
                for w,u in g[v].items():
                    diff[t][w]+=z*u
        for (A,i),row in rows.items():
            for t,z in row.items():
                for v,u in row.items():
                    diff[t][v]-=2*z*u
                    M[t][v]+=(-140 if len(A)==1 else 134)*z*u
        assert all(not any(row.values()) for row in diff.values())
        assert psd([[M[t][v] for v in ts] for t in ts])
        print(f'h={h}, size={size}, exterior identity and PSD passed.',flush=True)
    assert count==comb(128,3)
    print(f'Block multiplicities cover {count} exterior columns.')


def coefficients(L):
    B=[]
    for j,y in enumerate(L):
        x=15-4*j
        e=(-1)**j
        B.append(list(map(Q,[128*(j==0),1,x,128*(j==7),e,e*x,
                             -e*((x*x-15)//2),-e*((x**3-43*x)//6),y])))
    for i in range(8):
        k=next(k for k in range(i,8) if B[k][i])
        B[i],B[k]=B[k],B[i]
        B[i]=[v/B[i][i] for v in B[i]]
        for k in range(8):
            if k!=i:
                B[k]=[u-B[k][i]*v for u,v in zip(B[k],B[i])]
    return tuple(row[-1] for row in B)


def quadratic(co):
    a,b,c,d=co[:4]
    return 9*a+3*b+11*c+d,-6*a-2*b-10*c+2*d,a+b+c+d


lo,hi=Q('.216671864242'),Q('.216671864243')


def intervals():
    for i,y in enumerate((lo,hi)):
        f,g,h=quadratic(coefficients([128/(4*j-y) for j in range(8)]))
        assert h>0 and (4*f*h-g*g)*(-1)**i<0
    for bits in product((lo,hi),repeat=8):
        co=coefficients([128/(4*j-y) for j,y in enumerate(bits)])
        f,g,h=quadratic(co)
        assert h>0 and 0<f<Q('.16952')
        assert Q('.16133')< -g/(2*h)<Q('.16134')
        for x,v in zip(co[2:],[99816,25251,4888,6433,685,9447]):
            assert Q(v,100000)<x<Q(v+1,100000)
    print('Root signs and all 256 interval vertices passed.')


def scalar():
    # Each tuple uses the order delta, e, X, Y, W, Q.
    A,B=Q('.14'),Q('.134')
    low,high=Q('.85'),Q('1.12')
    def absorb(row,loss):
        d,e,x,y,w,q=row
        assert min(x,y)>-loss
        return (d-loss*Q(24,7)+min(0,q+loss*Q(6,7))/2,e,w-loss*Q(6,7))
    for bit in product((0,1),repeat=7):
        c,d,j,k,l,m,s=[Q(a+b,100000) for a,b in
                       zip([99816,25251,4888,6433,685,9447,16133],bit)]
        r=(c-d)/2
        C=((c+d)/2,r,A*r-k,l-B*r,m,-j)
        assert all(x>Q(y) for x,y in zip(absorb(C,Q('.0432')),('.470','.372','.0574')))
        assert 2*s*(c-d)<Q('.241') and m<c/8
        for h in map(Q,('.36','.59')):
            g=Q('1.75')-h
            common=(g,Q('.25')+g*A,Q('.25')-g*B)
            coarse=(high+h,*common,high/4,0)
            assert min(absorb([8*x-y for x,y in zip(C,coarse)],Q('.545')))>0
            fine=(h-Q('.5'),*common,(high-Q('.5'))/8,0)
            cost=(2*s*c,0,0,s*l,s*c/4,0)
            assert min(absorb([x-y-Q('.088')*z for x,y,z in zip(C,cost,fine)],Q('.053')))>0
            assert min(absorb([x-y for x,y in zip(C,cost)],Q('.053')))>0
            assert 2*s*c>Q('.088')*(high+1)
    budget=Q('.16952')
    for a,b in zip(('.470','.372','.0574'),('.361','.456','2.96')):
        assert Q(a)*Q(b)>budget
    for D,e,W in ((Q('.361'),0,0),(0,Q('.456'),0),(0,0,Q('2.96'))):
        R=Q(24,7)*D+Q(6,7)*W
        assert low**2<1-(D+B*R)/2 and 1+(e+A*R)/2<high**2
    assert (2-high**2*(high-1))/(2*(high+1))>Q('.36')
    assert (2+1-low)/(2*(low+1))<Q('.59')
    Z=3+2*low*(low-1)
    assert Z/2>8*budget and Z*Q('.088')>Q('.241')
    print('Scalar comparisons and two overlap absorptions passed.')


def graphs():
    # Walsh expansion of 128 times the inverse of (14-y)I-2 Adj.
    def green(y,d):
        return sum(Q((-1)**i*comb(d,i)*comb(7-d,j),1)/(4*(i+j)-y)
                   for i in range(d+1) for j in range(8-d))
    kernels=[[green(y,d) for d in range(8)] for y in (lo,hi)]
    counts=defaultdict(int)
    for t in combinations(range(128),3):
        key=tuple(sorted((i^j).bit_count() for i,j in combinations(t,2)))
        counts[key]+=1
    for key in counts:
        for endpoint,K in enumerate(kernels):
            d=K[0]
            x,y,z=[K[i] for i in key]
            det=d**3+2*x*y*z-d*(x*x+y*y+z*z)
            assert det!=0 and (det>0)==(endpoint==1 and key==(1,1,2))
    count=counts[1,1,2]
    assert count==2688
    print(f'Checked {len(counts)} deletion classes. Exactly {count} path deletions in the top interval.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    intervals()
    scalar()
    exterior()
    graphs()
