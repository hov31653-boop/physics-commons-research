"""Exact checks for PC-6940 at n=6, k=61. Python 3.10+."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import runpy

base = runpy.run_path(str(Path(__file__).resolve().parents[1]/'verify.py'))


def bilinear():
    for x in (13,-11,5,-3):
        assert (x*x-13)//2-x-1 == {13:64,-11:64}.get(x,0)
        assert (x**3-37*x)//6+3*x-5 == {13:320,-11:-192}.get(x,0)
    # Integer test on the computational generators of the two-plane formulas.
    table=[list(base['pauli'](i,6)) for i in range(64)]
    def form(u,v,indices):
        phase=0
        for j in range(12,0,-2):
            u,b=table[u][j]
            phase-=b
        for j in reversed(indices):
            v,b=table[v][j]
            phase+=b
        return (1j**(phase%4)) if u==v else 0
    def evaluate(v,w,indices):
        return sum(a*b*form(i,j,indices) for i,a in v.items() for j,b in w.items())
    def determinant(v,w,indices):
        return (evaluate(v,v,indices)*evaluate(w,w,indices)
                -evaluate(v,w,indices)*evaluate(w,v,indices))
    count=0
    for i in (0,1,3,7,13,21):
        v={i:1,i^23:1j,i^3:2}
        w={i^63:2+1j,i^62:-1j,i^7:1,i^53:3}
        a=evaluate(v,w,())**2
        b=sum(evaluate(v,w,(j,))**2 for j in range(13))
        assert sum(determinant(v,w,A) for A in combinations(range(13),2))==3*(a+b)
        assert sum(determinant(v,w,A) for A in combinations(range(13),3))==15*a-9*b
        count+=1
    print(f'Alternating spectral residuals and {count} sample pairs passed.')


def exterior():
    table = [list(base['pauli'](a,6)) for a in range(64)]
    def partner(a):
        phase = 0
        for i in (12,10,8,6,4,2):
            a,b = table[a][i]
            phase += b
        assert phase%2 == 0
        return a,(-1)**(phase//2)
    J = [partner(i) for i in range(64)]
    # For each alternating form strip a common factor i from Y strings.
    forms = [[] for _ in range(64)]
    for a,(f,z) in enumerate(J):
        assert J[f] == (a,-z)
        forms[a].append((f,z))
        for j,(b,p) in enumerate(table[f]):
            assert p%2 == (j>0 and j%2==0)
            # beta_j(a,b) = <Ja,S_j b>, hence conjugate the entry S_j[b,f].
            forms[a].append((b,z*(-1)**((-p)//2)))
    for a in range(64):
        for l,(b,z) in enumerate(forms[a]):
            assert forms[b][l] == (a,-z)
    G,rows,cols = {},defaultdict(dict),defaultdict(list)
    for t in combinations(range(64),3):
        g = base['grouped'](t,6)
        assert g == base['direct'](t,table)
        G[t] = g
        for i in range(3):
            a,b = t[(i+1)%3],t[(i+2)%3]
            for j,(f,z) in enumerate(forms[a]):
                if b==f:
                    key = (j,t[i])
                    assert t not in rows[key]
                    rows[key][t] = z
                    cols[t].append((key,z))
    assert len(G)==41664 and len(rows)==14*64
    assert all(len(row)==31 for row in rows.values())
    M = {}
    for t,g in G.items():
        diff = defaultdict(int)
        diff[t] -= 45
        m = defaultdict(int)
        m[t] += 25
        for u,b in g.items():
            assert G[u][t]==b
            diff[u] -= 4*b
            m[u] += 5*b
            for v,c in G[u].items():
                diff[v] += b*c
        for key,b in cols[t]:
            for v,c in rows[key].items():
                diff[v] -= 4*b*c
                if key[0]:
                    m[v] += b*c
        assert not any(diff.values())
        M[t] = base['nonzero'](m)
    print('All 41664 exterior columns and 896 contraction rows passed.',flush=True)
    def apply(col):
        out = defaultdict(int)
        for u,a in col.items():
            for v,b in M[u].items():
                out[v] += a*b
        return out
    for t,col in M.items():
        for u,a in col.items():
            assert M[u][t]==a
        p = apply(col)
        for u,a in col.items():
            p[u] -= 70*a
        p = base['nonzero'](p)
        z = apply(p)
        for u,a in p.items():
            z[u] -= 103*a
        assert not any(z.values())
    print('M(M-70I)(M-103I)=0 on every column.',flush=True)


def coefficients(L):
    # Interpolate L_j = 64a [j=0] + b + c x + 64d [j=6]
    #                   + (-1)^j (E-H x-K(x^2-13)/2), x=13-4j.
    K=(L[1]-2*L[3]+L[5])/64
    def residual(j):
        x=13-4*j
        return L[j]+(-1)**j*K*(x*x-13)/2
    v=(residual(2)-residual(4))/8
    w=(residual(1)-residual(3))/8
    i=residual(2)-5*v
    k=residual(1)-9*w
    b,c,E,H=(i+k)/2,(v+w)/2,(i-k)/2,(w-v)/2
    a=(residual(0)-i-13*v)/64
    d=(residual(6)-i+11*v)/64
    for j in range(7):
        x=13-4*j
        assert L[j]==64*a*(j==0)+b+c*x+64*d*(j==6)+(-1)**j*(E-H*x-K*(x*x-13)/2)
    return a,b,c,d,E,H,K


def quadratic(co):
    a,b,c,d,E,H,K=co
    return 9*a+3*b+11*c+d,-6*a-2*b-10*c+2*d,a+b+c+d


lo,hi=Q('.362287060318'),Q('.362287060319')


def intervals():
    for i,y in enumerate((lo,hi)):
        f,g,h=quadratic(coefficients([64/(4*j-y) for j in range(7)]))
        assert h>0 and (4*f*h-g*g)*(-1)**i<0
    for bits in product((lo,hi),repeat=7):
        co=coefficients([64/(4*j-y) for j,y in enumerate(bits)])
        f,g,h=quadratic(co)
        assert h>0 and 0<f<Q('.13937')
        assert Q('.18955')< -g/(2*h)<Q('.18956')
        for x,v in zip(co[2:],[71587,19930,8648,2606,15396]):
            assert Q(v,100000)<x<Q(v+1,100000)
    c,d,E,H,K,s=map(Q,['.71587','.19930','.08649','.02606','.15396','.18956'])
    C,D=Q('.71588'),Q('.19931')
    assert c/4>Q('.15397')
    assert (C-d)/10-H<E
    assert Q('.13937')/((c+d)/2-E)<Q('.376')
    assert Q('.13937')/((c-D)/2)<Q('.54')
    assert Q('.13937')/(K-E/2)<Q('1.26')
    m=2*Q('.18955')*(c-D)
    M=2*s*(C-d)
    assert ((c+d)/2-2*s*C)/M>Q('.950')
    assert 1/(4*s)>Q('1.318')
    assert E/m<Q('.442')
    assert ((C-d)/10-H*(1-s))/m<Q('.157')
    assert (K-s*C/2)/M>Q('.439')
    assert c/(C-d)>Q('1.385')
    print('Secular signs and all 128 interval vertices passed.')


def scalar():
    l,h=Q('.87'),Q('1.13')
    assert l*l<1-Q('.6')*Q('.376') and 1+Q('.54')/2<h*h
    assert Q('.05')*Q('1.26')<Q('.6')*Q('.376')
    assert max(Q('1.75')*Q('.54'),(h+Q('.5'))*Q('.376'),
               (h/2+Q('.25'))*Q('1.26'))<Q('1.03')
    assert 4*l>2*(h*h-h+Q('.5'))*(2*h-1)
    assert 2*l*l-Q('.25')-(l*l-l+Q('.5'))**2>Q('1.03')
    assert (2-h*h*(h-1))/(2*(h+1))>Q('.38')
    assert (2+l*l*(1-l))/(2*(1+l))<Q('.57')
    assert 4+2*l*(l-1)-1>Q('2.75')
    z=Q('2.75')
    loss=z*Q('.442')+Q('.5')
    assert loss>z*Q('.157')+Q('.2')*Q('.57')+Q('.15')
    assert z*Q('.950')-Q('.57')+Q('.5')>loss
    assert z*Q('.439')+Q('.125')-h/4>loss/2
    assert z*Q('1.318')+Q('.38')>Q('1.75')
    assert z*Q('1.385')>h+1
    print('Leakage and comparison inequalities passed.')


def graphs():
    def pd(v,y):
        z=12*y.denominator-y.numerator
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
    for t in combinations(range(64),3):
        key=tuple(sorted((i^j).bit_count() for i,j in combinations(t,2)))
        count+=int(key==(1,1,2))
        if key in found:
            continue
        found.add(key)
        v=[i for i in range(64) if i not in t]
        assert pd(v,lo)
        assert pd(v,hi)==(key!=(1,1,2))
    assert count==960
    print(f'Checked {len(found)} deletion classes. Exactly {count} path deletions in the top interval.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    intervals()
    scalar()
    bilinear()
    graphs()
    exterior()
