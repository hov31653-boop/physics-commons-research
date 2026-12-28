"""PC-90177. Exhaustive necessary-condition calculation for d=6543.
Python 3.12, NumPy and python-flint. Optional argument --hermite.
"""
import sys,os,json
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from math import comb
from flint import fmpz_poly as poly, fmpq_poly as qp

def sturm(p):
 a=poly(list(reversed(p)))
 b=a.derivative()
 while b.degree()>0:
    z=qp(a)%qp(b)
    if z.is_zero():return True
    a,b=b,-z.numer()
    if b.degree()+1!=a.degree() or b.leading_coefficient()<=0:return False
 return True

def interval(p):
 n=len(p)-1
 f=poly(p[::-1])
 g=f.derivative()
 j=g.gcd(g.derivative())
 if j.degree()>0:
    h=qp(f)%qp(j)
    if h.degree()>0 or h[0].denominator!=1:return 1,0
    return -int(h[0]),-int(h[0])
 lb=-2**120
 ub=-lb
 m=1<<24
 for x in np.roots([int(v) for v in reversed(g.coeffs())]):
    t=round(m*float(x.real))
    value=p[0];one=two=0;den=1
    for v in p[1:]:
        den*=m
        two=two*t+2*one
        one=one*t+value
        value=value*t+v*den
    z=(n-1)*one**2-n*value*two
    w=n*den*two
    if w>0:ub=min(ub,z//w)
    elif w<0: lb=max(lb,-((-z)//w))
 return lb,ub

def hermite(p):
 # The power sums of real roots must give a PSD Hankel matrix.
 from flint import fmpz_mat
 n=len(p)-1
 m=[n]
 for k in range(1,2*n-1):
    v=-sum(p[j]*p[0]**(j-1)*m[k-j] for j in range(1,min(k,n+1)))
    if k<=n:v-=k*p[k]*p[0]**(k-1)
    m.append(v)
 H=fmpz_mat([[m[i+j] for j in range(n)] for i in range(n)])
 return all(x>=0 for x in (-H).charpoly().coeffs())

def grid(d,test):
 a=5+2*(d%2)
 u=int(d%4 in (1,2))
 p=[16,8*a,4*(495+a*a),2*(6*(19635-2*d)+1485*a+a**3)]
 c=[1]
 def newton(k):return -sum(p[k-i]*c[i] for i in range(1,k))
 for k in range(1,4):
    c.append((newton(k)-p[k])//k)
 states=[(c,p)]

 for k in range(4,17):
    hh=[]
    q=2**(3+k//2+int(k%4==0))
    q2=2*q if k%8 in [0,1,2,5,6] else q
    target=q*u if k%8 in [0,1,5] else 0
    h=k&-k
    step=q2//h
    factor=pow(k//h,-1,step)
    for c,p in states:
        z=newton(k)
        if (z-target)%h:continue
        r=(z-target)//h*factor%step
        prefix=[comb(16-j,k-j)*v for j,v in enumerate(c)]
        l,b=interval(prefix+[0])
        if b-l>1000000: raise ArithmeticError()
        for e in range(l+(r-l)%step,b+1,step):
            if test(prefix+[e]):hh.append((c+[e],p+[z-k*e]))
    states=hh
    print(k,len(states),flush=True)
 return [c for c,p in states if any(c[8:]) or (p[4]%128==p[5]%128==p[6]%256==0)]

def report(rows):
 cases=[]
 for c in sorted(rows):
    q=poly(c[::-1])
    while q(0)==0:q=q//poly([0,1])
    s=q
    while s(2)==0:s=s//poly([-2,1])
    product=abs(s(0)*s(2))
    if product%2**s.degree():raise ArithmeticError()
    data=[q.degree(),int(abs(q(0))),s.degree(),int(product//2**s.degree())]
    print(json.dumps(c),data)
    r,l=data[2:]
    if l>={3:337,4:256,5:486,6:360,7:500}[r]:
        cases.append(data)
 if sorted(cases)!=[[8,768,3,576],[8,1536,4,288]]:raise ArithmeticError(cases)
 print("After the previous product tests",sorted(cases))

if __name__=='__main__':
 report(grid(6543,hermite if "--hermite" in sys.argv else sturm))

