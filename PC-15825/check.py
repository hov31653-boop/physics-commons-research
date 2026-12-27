"""Rational certificates for the five-probe example and the tight bound."""
from fractions import Fraction as Q
from itertools import product

def f(x):
    return ((9*x-14)*x+7)*x-1

lo=Q(241085906718577035,10**18)
hi=lo+Q(1,10**18)
assert Q(2,9)<lo<hi<Q(1,3) and f(lo)<0<f(hi)
# f' is decreasing on [0,1/3] and positive there.
assert 54*Q(1,3)-28<0 and 27*Q(1,3)**2-28*Q(1,3)+7>0
assert Q(5,36)<Q(144651544031146221,10**18)==3*lo/5
assert 3*hi/5<Q(144651544031146222,10**18)
print('root strictly between',lo,hi)
print('gap strictly between 0.144651544031146221 and 0.144651544031146222')

# Direct numerator of the secular test versus its simplified polynomial.
# A grid of four values per variable suffices for polynomials of degree <= 3.
def num(t,r):
    return 3*t*(1-t)*(1-2*t-r)+t*(1-2*t)*(1+3*t-3*r)-(1+3*t-3*r)*(1-2*t-r)
for t,r in product(map(Q,range(4)),repeat=2):
    assert num(t,r)==(9*r-2)*t*t+(3-9*r)*t-(1-3*r)*(1-r)
    assert num(r,r)==f(r)

# Direct Z/3 character enumeration for matrix entries (row, column).
for k in (1,2):
    E=[(a,b) for b in range(3) for a in range(3) if (b-a)%3==k]
    assert sorted(b for a,b in E)==[0,1,2]
    for t in [lo,hi,Q(1,4)]:
        p=[t,t,1-2*t]
        sums=[sum(p[a]*p[b] for a,b in E if (b==2)==last) for last in [False,True]]
        assert sums==[t*(1-t),t*(1-2*t)]
        w=3*t
        den=[1+3*t-w,1+3*t-w,3*p[2]-w]
        assert all(v>0 for v in den)
        g=sum(3*p[a]*p[b]/den[b] for a,b in E)
        assert (g-1)*(1-3*t)==f(t)
print('two nontrivial character blocks and secular identities verified')

def mv(M,x):
    return [sum(a*b for a,b in zip(row,x)) for row in M]
def diag_block(t):
    p=[t,t,1-2*t]
    return [[3*(p[i]*(i==j)-p[i]*p[j]) for j in range(3)] for i in range(3)]
for t in [lo,hi,Q(1,4)]:
    for x,z in [([1,1,1],0),([1,-1,0],3*t),([1,1,-2],9*t*(1-2*t))]:
        assert mv(diag_block(t),x)==[z*a for a in x]

# Complement Bloch Gram for pairs of opposite corners, apex last.
K=[[1 if i==j else -Q(1,4) if 4 in (i,j) else
    -Q(7,8) if i//2==j//2 else Q(1,16) for j in range(5)] for i in range(5)]
for x,z in [([1]*5,0),([1,1,-1,-1,0],0),([1,-1,0,0,0],Q(15,8)),
            ([0,0,1,-1,0],Q(15,8)),([1,1,1,1,-4],Q(5,4))]:
    assert mv(K,x)==[z*a for a in x]
assert (10-2*Q(15,8))/45==Q(5,36)
assert Q(11,16)>Q(4,5)**2
assert Q(5,4)/(Q(8,5)**2)<Q(1,2)
print('diagonal block, balanced-vector estimates and square-pyramid gap 5/36 verified')
