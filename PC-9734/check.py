"""Independent finite checks, Python 3.9+. No global optimizer."""
from fractions import Fraction as F
from math import isqrt, comb

if not __debug__:
    raise RuntimeError("assertions must be enabled")
assert F(15,16)**3 > F(1,2) and F(17,16)**3 < F(3,2)
for N in list(range(2,4097))+[10**9]:
    L=(N-1).bit_length()
    M=2**(14+5*L)
    D=16+6*L
    m=1
    while m*m < 4096*N:
        m*=2
    assert m*m < 16384*N
    assert F(6,M)**2*N < (F(1,3)-F(1,8))**2
    assert F(192*N**3,M)<F(1,4)
    assert F(100*N**3,2**D)<F(1,4)
print("Separation, mesh, error checks passed for 4096 sizes")

def cover(b,m):
    # Work in fine row units on [0,2m].
    p=0
    while p<b:
        h=1
        while h<m and p%(2*h)==0 and p+129*(2*h)<=b:
            h*=2
        yield p,h,p+129*h<=b
        p+=h
m=1024
past=[]
for b in range(2*m+1):
    rows=list(cover(b,m))
    assert sum(h for _,h,_ in rows)==b
    assert sum(not far for _,_,far in rows)<=129
    ends={p for p,_,_ in rows}
    assert all(p not in ends for start,h,_ in past for p in range(start+1,start+h))
    for start,h,far in rows:
        if far:
            assert 128*h<=b-start-h<=258*h
        else:
            assert h==1
    past=rows
print("All 2049 sweep boundaries checked at m=1024")

def root(q,d):
    return F(isqrt(q.numerator*2**(2*d)//q.denominator),2**d)

# A northern chart source patch, y=(3/5,4/5,0), w=1/256.
# Use a lower test degree for the algebraic identity on a small sample.
D=12
pts=[(F(1,4)+F(i,1024),F(i,4096)) for i in range(3)]
H={(0,0):F(2),(1,0):F(-12,5),(0,1):F(-16,5),(2,0):F(2),(0,2):F(2)}
def ev(poly,u):
    x,y=u
    return sum(v*x**i*y**j for (i,j),v in poly.items())
def mul(a,b):
    out={}
    for (i,j),c in a.items():
        for (k,l),v in b.items():
            key=i+k,j+l
            out[key]=out.get(key,0)+c*v
    return out
H0=ev(H,pts[0])
q={k:v/H0 for k,v in H.items()}
q[0,0]-=1
coef=[F((-1)**j*comb(2*j,j),4**j) for j in range(D+1)]
T={}
for c in reversed(coef):
    T=mul(T,q)
    T[0,0]=T.get((0,0),0)+c
C=root(1/H0,D)
A=[root(1+x*x+y*y,D) for x,y in pts]
mom={k:sum(w*x**k[0]*y**k[1] for w,(x,y) in zip(A,pts)) for k in T}
aggregate=C*sum(mom[k]*v for k,v in T.items())
direct=0
for w,u in zip(A,pts):
    q0=ev(q,u)
    assert abs(q0)<=F(1,2)
    approx=w*C*sum(c*q0**j for j,c in enumerate(coef))
    direct+=approx
    exact2=(1+u[0]**2+u[1]**2)/ev(H,u)
    eps=F(10,2**D)
    assert 0<approx-eps and (approx-eps)**2<=exact2<=(approx+eps)**2
assert direct==aggregate
print("Exact weighted moment contraction equals direct degree-12 sum")

