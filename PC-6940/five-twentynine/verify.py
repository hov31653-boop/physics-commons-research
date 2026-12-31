"""Exact tests for PC-6940 at n=5, k=29. Python 3.10+."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import runpy

base = runpy.run_path(str(Path(__file__).resolve().parents[1]/'verify.py'))


def exterior():
    # For J use complex conjugation followed by the five imaginary strings
    # in reverse order of action, suppressing a common phase.
    table = [list(base['pauli'](a,5)) for a in range(32)]
    def partner(a):
        phase=0
        for i in (10,8,6,4,2):
            a,b=table[a][i]
            phase+=b
        assert phase%2==1
        return a,(-1)**((phase-1)//2)
    J=[partner(i) for i in range(32)]
    for i,(j,s) in enumerate(J):
        assert J[j]==(i,-s)
    G={}
    C=defaultdict(dict)
    for t in combinations(range(32),3):
        G[t]=base['grouped'](t,5)
        assert G[t]==base['direct'](t,table)
        for i in range(3):
            a,b=t[(i+1)%3],t[(i+2)%3]
            if J[a][0]==b:
                C[t[i]][t]=J[a][1]
    assert len(C)==32
    extra={}
    for row in C.values():
        assert len(row)==15
        check=defaultdict(int)
        for t,s in row.items():
            assert t not in extra
            extra[t]={u:s*r for u,r in row.items()}
            check[t]+=11*s
            for u,w in G[t].items():
                check[u]+=w*s
        assert not any(check.values())
    for t,col in G.items():
        diff=defaultdict(int)
        diff[t]-=45
        for u,w in col.items():
            assert G[u][t]==w
            diff[u]-=4*w
            for v,x in G[u].items():
                diff[v]+=w*x
        for u,w in extra.get(t,{}).items():
            diff[u]-=8*w
        assert not any(diff.values())
    print('All 4960 exterior columns and 32 contraction rows passed.')


def coefficients(L):
    # Match the six eigenvalues. Even and odd lines determine four coefficients.
    v=(L[2]-L[4])/8
    w=(L[1]-L[3])/8
    j=L[2]-3*v
    k=L[1]-7*w
    b,c,E,H=(j+k)/2,(v+w)/2,(k-j)/2,(w-v)/2
    a=(L[0]-j-11*v)/32
    d=(L[5]-k+9*w)/32
    for i in range(6):
        t=11-4*i
        assert L[i]==32*a*(i==0)+b+c*t+32*d*(i==5)-(-1)**i*(E+H*t)
    return a,b,c,d,E,H


def quadratic(y):
    a,b,c,d,E,H=coefficients([32/(4*i-y) for i in range(6)])
    return 9*a+3*b+11*c+d,-6*a-2*b-10*c+2*d,a+b+c+d


def intervals():
    lo,hi=Q('.601684051030'),Q('.601684051031')
    for i,y in enumerate((lo,hi)):
        f,g,h=quadratic(y)
        assert h>0 and (4*f*h-g*g)*(-1)**i<0
    for bits in product((lo,hi),repeat=6):
        a,b,c,d,E,H=coefficients([32/(4*j-y) for j,y in enumerate(bits)])
        f,g,h=9*a+3*b+11*c+d,-6*a-2*b-10*c+2*d,a+b+c+d
        assert h>0 and 0<f<Q('.12671')
        assert Q('.22907')< -g/(2*h)<Q('.22908')
        for x,v in zip((c,d,E,H),[55350,17034,7546,27261]):
            assert Q(v,100000)<x<Q(v+1,100000)
    c,d,E,H,s=map(Q,['.55350','.17034','.07546','.27261','.22908'])
    C,D=Q('.55351'),Q('.17035')
    assert c/2>Q('.27262')
    loss=(C-d)/5-E
    assert loss>0
    assert Q('.12671')/((c+d)/2-loss)<Q('.352')
    assert Q('.12671')/((c-D)/2)<Q('.665')
    assert Q('.12671')/(H-loss/2)<Q('.467')
    K=2*s*(C-d)
    assert ((c+d)/2-2*s*C)/K>Q('.61')
    assert 1/(4*s)>Q('1.09')
    assert (H-s*C)/K>Q('.82')
    assert c/K>Q('1.44')
    assert ((C-d)/5-E*(1-s))/(2*Q('.22907')*(c-D))<Q('.11')
    print('Secular signs and 64 interval vertices passed.')


def scalar():
    l,h=Q('.86'),Q('1.16')
    assert l*l<1-Q('.7')*Q('.352') and 1+Q('.665')/2<h*h
    assert max(Q('1.75')*Q('.665'),(h+Q('.30'))*Q('.352'),
               (h+Q('.15'))*Q('.467'))<Q('1.17')
    assert 4*l>2*(h*h-h+Q('.2'))*(2*h-1)
    assert 2*l*l-Q('.04')-(l*l-l+Q('.2'))**2>Q('1.17')
    assert (2-h*h*(h-1))/(2*(1+h))>Q('.38')
    assert (2+l*l*(1-l))/(2*(1+l))<Q('.57')
    assert 4+2*l*(l-1)-Q('1.6')>Q('2.15')
    z=Q('2.15')
    loss=z*Q('.11')+Q('.57')*Q('.4')+Q('.30')
    assert z*Q('.61')-Q('.57')+Q('.2')>loss
    assert z*Q('.82')+Q('.1')-h/2>loss/2
    assert z*Q('1.09')+Q('.38')>Q('1.75')
    assert z*Q('1.44')>h+1
    print('Leakage and comparison inequalities passed.')


def graphs():
    # Positive definiteness on one representative of each distance triple.
    def pd(v,y):
        z=10*y.denominator-y.numerator
        M=[[z if i==j else -2*y.denominator*int((i^j).bit_count()==1)
            for j in v] for i in v]
        prev=1
        for k in range(len(v)):
            pivot=M[k][k]
            if pivot<=0:
                return False
            for i in range(k+1,len(v)):
                for j in range(k+1,len(v)):
                    t=pivot*M[i][j]-M[i][k]*M[k][j]
                    assert t%prev==0
                    M[i][j]=t//prev
            prev=pivot
        return True
    found=set()
    count=0
    for t in combinations(range(32),3):
        key=tuple(sorted((i^j).bit_count() for i,j in combinations(t,2)))
        count+=int(key==(1,1,2))
        if key in found:
            continue
        found.add(key)
        v=[i for i in range(32) if i not in t]
        assert pd(v,Q('0.601684051030'))
        assert pd(v,Q('0.601684051031'))==(key!=(1,1,2))
    assert count==320
    print(f'Checked {len(found)} deletion classes. Exactly {count} path deletions in the top interval.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    exterior()
    intervals()
    scalar()
    graphs()
