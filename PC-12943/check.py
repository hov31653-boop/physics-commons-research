"""PC-12943. Independent exact vertex enumeration in simple-root coordinates."""
from fractions import Fraction as F
from itertools import combinations
if not __debug__: raise RuntimeError("enable assertions")
I=range(6)
unit=[tuple(int(i==j) for i in I) for j in I]
A=[[2*int(i==j)-int((min(i,j),max(i,j)) in [(0,1),(1,2),(2,3),(3,4),(2,5)]) for j in I] for i in I]
def solve(rows,bs):
    M=[list(map(F,row))+[F(v)] for row,v in zip(rows,bs)]
    for i in I:
        j=next((j for j in range(i,6) if M[j][i]),None)
        if j is None: return None
        M[i],M[j]=M[j],M[i]
        q=M[i][i]
        M[i]=[x/q for x in M[i]]
        for j in I:
            if i!=j and M[j][i]:
                M[j]=[u-M[j][i]*v for u,v in zip(M[j],M[i])]
    return tuple(row[-1] for row in M)

B=[solve(A,e) for e in unit]
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def norm(u):
    return sum(x*dot(row,u) for x,row in zip(u,B))
roots=set(unit)
todo=list(unit)
while todo:
    c=todo.pop()
    for i,row in enumerate(A):
        x=list(c)
        x[i]-=dot(row,c)
        v=tuple(x)
        if v not in roots:
            roots.add(v)
            todo.append(v)
P=frozenset(x for x in roots if min(x)>=0)
assert len(roots)==72 and len(P)==36
def maxima(R):
    return sorted(x for x in R if not any(all(u<=v for u,v in zip(x,y)) and x!=y for y in R))
theta,=maxima(P)
def bound(R,h,c,cap=theta,extra=()):
    top=maxima(R)
    planes=[(v,0) for v in unit]+[(cap,h)]+[(x,c) for x in top]+list(extra)
    assert min(cap)>0
    best=(0,())
    for combo in combinations(planes,6):
        u=solve(*zip(*combo))
        if u is not None and min(u)>=0 and dot(cap,u)<=h and all(dot(x,u)<=c for x in top) and all(dot(x,u)<=b for x,b in extra):
            best=max(best,(norm(u),u))
    return best

def ip(x,y):
    return dot(x,[dot(row,y) for row in A])
def sumvec(S):
    return tuple(map(sum,zip(*S)))
def clique(S):
    return all(ip(x,y)==1 for x,y in combinations(S,2))

assert roots==set(P)|{tuple(-v for v in x) for x in P}
assert all(ip(x,x)==2 for x in roots)
assert all(ip(x,y)<=1 for x,y in combinations(roots,2))
assert min(theta)>0 and all(ip(theta,x)>=0 for x in P)
assert all(B[i][j]==B[j][i] for i in I for j in I)
assert all(dot(A[i],B[j])==int(i==j) for i in I for j in I)

alpha=F(1733,1000)
C=F(2611,2500)
C3=F(144,125)
assert alpha**2>3 and 1<C<C3<alpha
for r,c in [(F(1,39),C),(F(9,100),C3)]:
    assert r<F(1,2)
    assert c-1+r*r/2>0 and (c-1+r*r/2)**2>=3*r*r*(1-r*r/4)
print("Roots",len(roots),"positive",len(P),"highest",theta)

def require(tag,vals):
    assert vals and max(vals)<2
    print(tag,len(vals),"polytopes, largest squared norm",max(vals))
states={P}
for k in range(6):
    if k<=3:
        require("k="+str(k),[bound(R,alpha,C3)[0] for R in states])
    if k==4:
        require("k=4",[bound(R,alpha,C)[0] for R in states])
    if k==5:
        require("k=5 nonclique",[bound(R,alpha,C)[0] for R in states if not clique(P-R)])
        require("k=5 clique, sum cap 7",[bound(R,alpha,C,extra=[(sumvec(P-R),7)])[0]
                                         for R in states if clique(P-R)])
        break
    states={R-{x} for R in states for x in maxima(R)}

# With no violated root the maximum squared norm is below two even without adding alpha.
assert bound(P,alpha,C)[0]<2
# A clique containing theta has all other members among its 20 friends.
friends=[x for x in roots if ip(x,theta)==1]
assert len(friends)==20 and set(friends)<=P
sets=[frozenset((theta,)+c) for c in combinations(friends,4) if clique(c)]
assert len(sets)==30
require("arbitrary clique with theta, sum cap 57/10",
        [bound(P-S,F(57,10),C,sumvec(S))[0] for S in sets])
assert (7+5*F(57,10))**2 > 30*42
print("Six-vector lower square", (7+5*F(57,10))**2, "upper",30*42)

