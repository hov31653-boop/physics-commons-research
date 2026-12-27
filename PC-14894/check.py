"""Exact PC-14894 checks. Kuang's numeric input from #9350, revision 12d8802, section 2."""
from fractions import Fraction as Q
from math import comb, factorial, isqrt, prod

if not __debug__: raise RuntimeError("assertions required")
rows = [
    [51742973,27712640,11656868,2928550,0,0,311089,176938,0,0],
    [-970181,-187060,407990,265798,0,0,43745,3848,0,0],
    [83493533,82680401],
    [493552,100584,-218566,-146427,0,0,-21776,-1725,0,0],
    [82591724,83591346],
    [56488740,33353797,16757922,6533960,1535691,0,0,193304,163665,47752],
    [-345306,-190843,12568,77752,17481,0,0,4784,-5728,-251],
    [84997804,84897059],
    [-42367,-25015,-12568,-4900,-1152,0,0,-145,-123,-8],
    [84843047,85062199],
]
def positive(P,a,b,depth=0):
    # Translate to midpoint. Bound all nonconstant terms by the 1-norm.
    m=(a+b)/2
    h=(b-a)/2
    terms=[h**i*sum(comb(j,i)*P[j]*m**(j-i) for j in range(i,len(P)))
           for i in range(len(P))]
    if terms[0]>sum(map(abs,terms[1:])): return 1
    assert depth<40 and terms[0]>0
    return positive(P,a,m,depth+1)+positive(P,m,b,depth+1)

# Legendre coefficients by the explicit Rodrigues expansion.
def leg(l,j):
    if j>l or (l-j)%2: return 0
    i=(l-j)//2
    return Q((-1)**i*comb(l,i)*comb(2*l-2*i,l),2**l)

def certify(n,data):
    a,y,vw,Y,VW=[[Q(c,10**8) for c in row] for row in data]
    assert all(c>=0 for c in a)
    scores=[]
    leaves=0
    for b,(v,w),ks in [(y,vw,range(5)),(Y,VW,range(5,n))]:
        assert all(c or not u for c,u in zip(a,b))
        p=[sum((a[l-1]-b[l-1])*leg(l,j) for l in range(1,11)) for j in range(11)]
        cut=Q(4,25)
        for c,lo,hi in [(v,Q(-1),cut),(w,cut,Q(1))]:
            f=[p[0]+c]+p[1:]
            E=[Q(1)]+[Q(0)]*21
            for j,x in enumerate(f):
                for k,z in enumerate(f):
                    E[j+k]-=2*x*z
                    E[j+k+1]+=2*x*z
            leaves+=positive(E,lo,hi)
        penalty=sum(u*u/c for c,u in zip(a,b) if c)*Q(n,4)
        scores.extend(((n-1-k)*v+k*w+sum(b)-sum(a)-penalty)/(n-1) for k in ks)
    print(n,"Taylor leaves",leaves,"lower millionths",int(min(scores)*10**6))
    return min(scores)

def root(q):
    b=10**12
    t=isqrt(q.numerator*b*b//q.denominator)
    return Q(t,b),Q(t+1,b)

a,b=root(Q(1,5))
lo=lambda t: root(1/(2-2*t))[0]
hi=lambda t: root(1/(2-2*t))[1]
Il=(Q(1,2)+5*(lo(-b)+lo(a)))/11
Iu=(Q(1,2)+5*(hi(-a)+hi(b)))/11
assert certify(11,rows[:5])+certify(13,rows[5:])-2*Iu>Q(59,10**6)
# H(1) = 1/2 - 5a(F(a)-F(-a)) + 2(F(-a)^3+F(a)^3).
upper=Q(1,2)-5*a*(lo(a)-hi(-a))+2*(hi(-a)**3+hi(b)**3)
assert Q(11,12)*(upper-Il)<1
assert 13**124>12**125 and sum(Q(8,3)**i/factorial(i) for i in range(8))>13
assert sum(Q(1,j) for j in range(1,10,2))+Q(8,3)<Q(9,2)
c=Q(241,250)
assert 1-Q(9,2)*Q(1,125)==c
assert prod(1+Q(1,50*j) for j in range(1,8,2))<1+(1-c)
assert Q(1,10)+Q(1,12)-Q(2,11)==Q(1,660)
gap=c*Q(59,10**6)-(1-c)/660
assert gap>Q(2,10**6)
print("Uniform defect exceeds",gap,"> 2/1000000")

