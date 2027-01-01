"""Exact checks at n=8, k=253. Python 3.10+."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path
import runpy

base = runpy.run_path(str(Path(__file__).resolve().parents[1]/'verify.py'))


def exterior():
    tab=[list(base['pauli'](i,8)) for i in range(256)]
    def J(a):
        p=0
        for i in range(16,0,-2):
            a,b=tab[a][i]
            p+=b
        assert p%2==0
        return a,(-1)**(p//2)
    forms=defaultdict(list)
    for r in (2,3):
        for I in combinations(range(17),r):
            for b in range(256):
                f,p=b,0
                for j in reversed(I):
                    f,q=tab[f][j]
                    p+=q
                a,z=J(f)
                assert J(a)==(f,z)
                assert p%2==sum(j>0 and j%2==0 for j in I)%2
                forms[a,b].append((I,z*(-1)**(p//2)))
    for (a,b),row in forms.items():
        assert forms[b,a]==[(I,-z) for I,z in row]
    count=0
    for h in range(2,9):
        ts=[t for t in combinations(range(1<<h),3)
            if sum(a.bit_count() for a in t)==h and t[0]|t[1]|t[2]==(1<<h)-1]
        count+=len(ts)*comb(8,h)*256
        rows=defaultdict(dict)
        g={}
        reps={}
        for t in ts:
            reps[tuple(sorted(a.bit_count() for a in t))]=t
            g[t]=base['grouped'](t,8)
            assert g[t]==base['direct'](t,tab)
            g[t][t]=g[t].get(t,0)+5
            for i in range(3):
                a,b=t[(i+1)%3],t[(i+2)%3]
                for I,z in forms[a,b]:
                    rows[I,t[i]][t]=z
        for scale,c2,c3,roots in ((20,0,1,(0,20,280,412,462)),
                                  (1000,-60,63,(0,1260,1560,14000,14146))):
            M={t:defaultdict(int,{v:scale*z for v,z in col.items()}) for t,col in g.items()}
            for (I,i),row in rows.items():
                c=c2 if len(I)==2 else c3
                for t,z in row.items():
                    for v,u in row.items():
                        M[t][v]+=c*z*u
            M={t:base['nonzero'](col) for t,col in M.items()}
            for t,col in M.items():
                for v,z in col.items():
                    assert M[v][t]==z
            def shift(col,r):
                out=defaultdict(int)
                for t,z in col.items():
                    for v,x in M[t].items():
                        out[v]+=x*z
                    out[t]-=r*z
                return base['nonzero'](out)
            for t in reps.values():
                y={t:1}
                for r in roots:
                    y=shift(y,r)
                if scale==1000:
                    out=defaultdict(int,shift(shift(y,0),15396))
                    for v,z in y.items():
                        out[v]+=166400*z
                    y=base['nonzero'](out)
                assert not y
        print(f'h={h}, size={len(ts)}, representatives={len(reps)}, both polynomials passed.')
    assert count==comb(256,3)
    print(f'Block multiplicities cover {count} columns.')


def coefficients(L):
    B=[]
    for j,y in enumerate(L):
        x=17-4*j
        a=[1,x]
        for r in range(1,4):
            a.append((x*a[-1]-(18-r)*a[-2])//(r+1))
        B.append(list(map(Q,[256*(j==0),1,x,256*(j==8)]+[(-1)**j*v for v in a]+[y])))
    for i in range(9):
        k=next(k for k in range(i,9) if B[k][i])
        B[i],B[k]=B[k],B[i]
        B[i]=[v/B[i][i] for v in B[i]]
        for k in range(9):
            if k!=i:
                B[k]=[u-B[k][i]*v for u,v in zip(B[k],B[i])]
    return tuple(row[-1] for row in B)


def quadratic(co):
    a,b,c,d=co[:4]
    return 9*a+3*b+11*c+d,-6*a-2*b-10*c+2*d,a+b+c+d


lo,hi=Q('.128080650933'),Q('.128080650934')
bounds=[14650328,3378716,-1360517,303327,479236,10255,-613561,1401063]


def intervals():
    for i,y in enumerate((lo,hi)):
        f,g,h=quadratic(coefficients([256/(4*j-y) for j in range(9)]))
        assert h>0 and (4*f*h-g*g)*(-1)**i<0
    for bits in product((lo,hi),repeat=9):
        co=coefficients([256/(4*j-y) for j,y in enumerate(bits)])
        f,g,h=quadratic(co)
        assert h>0 and 0<f<Q('.221')
        for x,v in zip(co[2:]+(-g/(2*h),),bounds):
            assert Q(v,10**7)<x<Q(v+1,10**7),(float(x),v)
    print('Root signs and all 512 interval vertices passed.')


# Entries are (constraint index: numerator), common denominator 10^8.
multipliers=[
    {1:67052,4:56421282,6:7898875,9:43162,11:14016922},
    {1:289098,2:130799,4:238092,6:695961,10:41733,11:224747949},
    {0:1906265,1:71537,4:297124142,6:16820109,9:18528,10:805286},
    {4:698311,5:19558216,9:115596,11:15513683},
    {1:518922,2:892259,4:114587182,6:13599170,9:74311},
    {1:22628,6:1576379,9:88821,10:91616},
    {1:22628,5:5963621,9:88821,10:91616},
    {1:577950,2:680807,4:69661598,6:10344107,9:56524},
    {1:25533,6:1589245,9:91685,10:60955},
    {1:25533,5:5950755,9:91685,10:60955},
]


def scalar():
    for i in range(10):
        D,X,Y,W,O,R,t,H,V,e=[Q(i==j) for j in range(10)]
        p=Q('.06')*X-Q('.063')*Y+e
        E=D+W/16+O/8-t-V/16
        Z=16*D+W+2*O-2*R
        q=Q(1,5)
        W1=W-(2*q-q*q)*V
        Z1=16*(D-2*q*E+2*q*q*H)+W1+2*O-2*(1-q)**2*R
        def transfer(U,L,g):
            return [L,Q(3,7)*(52*U+60*L)-g*(30*X+42*Y),
                    Q(3,7)*(13*U+5*L)-g*(15*X+3*Y)]
        rows=transfer(W,Z,1)+[W-V,Q('.75')*D-H,Q('1.113')*D-E,
              E+Q('.113')*D,D-2*E+2*H]+transfer(W1,Z1,1-q)+[p+Y/20]
        offsets=[sum(Q(a,10**8)*rows[j] for j,a in row.items()) for row in multipliers]
        assert all(a>=0 for row in multipliers for a in row.values())
        for bits in product((0,1),repeat=8):
            c,d,j,k,l,m,h,s=[Q(a+b,10**7) for a,b in zip(bounds,bits)]
            assert c>d>0 and j<0 and min(k,l,m,s)>0 and h<0
            assert 2*s*(c-d)<Q('.116')*Q('2.745')
            C=(c+d)/2*D+(c-d)/2*p-j*O-k*R-l*X-m*Y-h*W
            cost=C-2*s*(c*E-h*V-j*O)+s*s*(c+d)*H
            goals=[C,Q('2.5')*C+p-D,Q('2.5')*C+D-p]
            for h0 in map(Q,('.35','.6')):
                L=(Q('1.75')-h0)*p+(X+Y)/8+(h0+Q('1.226')*Q('1.15'))*D
                goals.append(6*C-L)
                for b in map(Q,('-1.15','-.5')):
                    goals.append(cost-Q('.116')*(L+(b-Q('1.15'))*E))
            # cost has a positive H*s^2 term. Use its independent lower bound.
            lower=cost-(s*s-Q(bounds[-1],10**7)**2)*(c+d)*H
            goals.insert(3,cost)
            assert len(goals)==len(offsets)
            for j,(g,o) in enumerate(zip(goals,offsets)):
                if j in (3,5,6,8,9):
                    g+=lower-cost
                assert g-o>Q('.00035'),(i,j,float(g-o))
    u,v=Q('.85'),Q('1.15')
    assert u*u<1-Q('1.25')*Q('.221') and v*v>1+Q('1.25')*Q('.221')
    assert (2-v*v*(v-1))/(2*(v+1))>Q('.35')
    assert (2+1-u)/(2*(u+1))<Q('.60')
    assert 3+2*u*(u-1)==Q('2.745') and Q('2.745')/2>6*Q('.221')
    assert 8*Q('.113')*Q('1.113')>1
    print('Ten rational certificates at 256 vertices and ten coordinates passed.')


def graphs():
    # Walsh expansion of 256 times the inverse of (16-y)I-2 Adj.
    def green(y,d):
        return sum(Q((-1)**i*comb(d,i)*comb(8-d,j),1)/(4*(i+j)-y)
                   for i in range(d+1) for j in range(9-d))
    kernels=[[green(y,d) for d in range(9)] for y in (lo,hi)]
    counts=defaultdict(int)
    for t in combinations(range(256),3):
        key=tuple(sorted((i^j).bit_count() for i,j in combinations(t,2)))
        counts[key]+=1
    for key in counts:
        for endpoint,K in enumerate(kernels):
            d=K[0]
            x,y,z=[K[i] for i in key]
            det=d**3+2*x*y*z-d*(x*x+y*y+z*z)
            assert det!=0 and (det>0)==(endpoint==1 and key==(1,1,2))
    count=counts[1,1,2]
    assert count==7168
    print(f'Checked {len(counts)} deletion classes. Exactly {count} path deletions in the top interval.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    intervals()
    scalar()
    exterior()
    graphs()
