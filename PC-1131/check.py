from fractions import Fraction as F
from math import comb

if not __debug__: raise RuntimeError("enable assertions")
def add(u,v): return u[0]+v[0],u[1]+v[1]
def scale(t,z): return t*z[0],t*z[1]
def mul(u,v): return u[0]*v[0]-u[1]*v[1],u[0]*v[1]+u[1]*v[0]
def norm(z): return z[0]**2+z[1]**2
def power(z,n):
    p=(F(1),F(0))
    for _ in range(n): p=mul(p,z)
    return p
def total(seq):
    val=(F(0),F(0))
    for z in seq: val=add(val,z)
    return val
def sub(u,v): return add(u,scale(-1,v))
def sphere(u,sign):
    q=norm(u)
    return (2*u[0]/(1+q),2*u[1]/(1+q),sign*(1-q)/(1+q))

points=[(F(1,4)+F(i,2048),F(i%5,4096)) for i in range(16)]
for u in points:
    for v in points:
        for sign in (1,-1):
            f=sub(u,v) if sign==1 else sub((1,0),mul(u,(v[0],-v[1])))
            chord=sum((a-b)**2 for a,b in zip(sphere(u,1),sphere(v,sign)))
            assert chord==4*norm(f)/((1+norm(u))*(1+norm(v)))
print("512 exact chord checks passed")

# Stress rounding on a deliberately coarse grid.
D=10
eps=F(1,2**14)
def rnd(z): return tuple(round(v/eps)*eps for v in z)
def direct(group,w):
    return [total(power(scale(1/(4*w),sub(u,group[0])),j) for u in group)
            for j in range(D+1)]
def merge(group,w):
    if len(group)==1: return direct(group,w),0
    size=len(group)//4
    result=[(F(0),F(0))]*(D+1)
    nodes=1
    for start in range(0,len(group),size):
        child=group[start:start+size]
        M,k=merge(child,w/2)
        nodes+=k
        alpha=scale(1/(4*w),sub(child[0],group[0]))
        assert norm(alpha)<=F(1,4)
        for j in range(D+1):
            result[j]=add(result[j],total(scale(F(comb(j,l),2**l),
                          mul(power(alpha,j-l),M[l])) for l in range(j+1)))
    result=list(map(rnd,result))
    exact=direct(group,w)
    assert all(norm(sub(u,v))<=(nodes*eps)**2 for u,v in zip(result,exact))
    return result,nodes
U,nodes=merge(points,F(1,64))
assert nodes==5 and U[0]==(16,0)
print("Two merge levels, five rounding nodes and ten complex orders passed")
for N in [*range(2,4097),10**9]:
    L=(N-1).bit_length()
    M=2**(14+5*L)
    m=1
    while m*m<4096*N: m*=2
    assert F(6,M)**2*N < F(5,24)**2
    assert F(24**2*N**5,M**2)<F(1,16)
    assert F(4*N**2+32*N*m*m,2**(40+8*L))<F(1,4)
print("Mesh and total surrogate error inequalities passed for 4096 sizes")

