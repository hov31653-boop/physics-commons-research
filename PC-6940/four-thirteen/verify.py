"""Exact arithmetic checks for PC-6940 at n=4, k=13. Python 3.10+."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import runpy


def coefficients(L):
    # Match 16/(4j-y) in each of the five Clifford components.
    c = (L[1]-L[3])/8
    e = (2*L[2]-L[1]-L[3])/4
    b = L[2]-c-e
    a = (L[0]-b-9*c-e)/16
    d = (L[4]-b+7*c-e)/16
    for j in range(5):
        assert L[j] == 16*a*(j==0)+b+(9-4*j)*c+16*d*(j==4)+(-1)**j*e
    return a,b,c,d,e


def quadratic(co):
    a,b,c,d,e = co
    return 9*a+3*b+11*c+d, -6*a-2*b-10*c+2*d, a+b+c+d


def check_interval():
    lo,hi = F(1003414160877,10**12),F(1003414160878,10**12)
    L = [[16/(4*j-y) for j in range(5)] for y in (lo,hi)]
    for i in range(2):
        f,g,h = quadratic(coefficients(L[i]))
        assert h>0 and (4*f*h-g*g)*(-1)**i < 0
    # All coefficients and f,g,h are linear in L. Test every box vertex.
    for mask in range(32):
        co = coefficients([L[(mask>>j)&1][j] for j in range(5)])
        a,b,c,d,e = co
        f,g,h = quadratic(co)
        assert h>0 and 0<f<F('0.13630')
        assert F('0.48555')<c<F('0.48556')
        assert F('0.16653')<d<F('0.16654')
        assert F('0.55518')<-e<F('0.55519')
        assert F('0.28949') < -g/(2*h) < F('0.28950')
    c,d,E,s=F('0.48555'),F('0.16653'),F('0.55518'),F('0.28950')
    C,D=F('0.48556'),F('0.16654')
    assert 2*F('0.13630')/(c+d)<F('.419')
    assert 2*F('0.13630')/(c-D)<F('.855')
    assert F('0.13630')/E<F('.246')
    scale=2*s*(C-d)
    assert ((c+d)/2-2*s*C)/scale>F('.24')
    assert 1/(4*s)>F('.86')
    assert E*(1-2*s)/scale>F('1.26')
    assert c/(C-d)>F('1.51')
    print('Secular signs and all 32 interval vertices passed.')


def check_leakage():
    l,h=F('.889'),F('1.2')
    assert l*l<1-F('.419')/2 and 1+F('.855')/2<h*h
    assert max(F(7,4)*F('.855'),h*F('.419'),2*h*F('.246'))<F('1.50')
    # 2u^2-1/25-(u^2-u+1/5)^2 increases on this interval.
    assert 4*l > 2*(h*h-h+F(1,5))*(2*h-1)
    assert 2*l*l-F(1,25)-(l*l-l+F(1,5))**2>F('1.50')
    assert (2-h*h*(h-1))/(2*(h+1))>F('.38')
    assert (2+l*l*(1-l))/(2*(l+1))<F('.56')
    assert 4+2*l*(l-1)-F('1.6')>F('2.18')
    assert F('2.18')*F('.24')+1-F('.56')-F('.8')>0
    assert F('2.18')*F('.86')+F('.38')-F(7,4)>0
    assert F('2.18')*F('1.26')+1-F('.8')-h>0
    assert F('2.18')*F('1.51')-h-1>0
    print('Leakage comparisons passed.')


def check_graphs():
    # Check adjacency radii by exact positive definiteness at two rational bounds.
    # In the open interval between these tests lie exactly the path deletions.
    def pd(v,y):
        z=8*y.denominator-y.numerator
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
    count=0
    for triple in combinations(range(16),3):
        v=[i for i in range(16) if i not in triple]
        path=sum((i^j).bit_count()==1 for i,j in combinations(triple,2))==2
        assert pd(v,F('1.003414160877'))
        assert pd(v,F('1.003414160878')) == (not path)
        count+=int(path)
    assert count==96
    print('All 560 graph deletions checked. Exactly 96 paths attain the top interval.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    runpy.run_path(str(Path(__file__).resolve().parents[1]/'verify.py'))['wedge'](4)
    check_interval()
    check_leakage()
    check_graphs()
