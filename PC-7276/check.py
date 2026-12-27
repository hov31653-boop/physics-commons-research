"""Full correlation sector, all numbers of Bob settings."""
from itertools import product, combinations, permutations
from collections import Counter
from math import gcd, lcm
from functools import cache
R = [(1,)+x for x in product((1,-1), repeat=3)]
E = list(combinations(range(4),2))
P = [tuple(int(i==a)+s*int(i==b) for i in range(4))
     for a,b in E for s in (1,-1)]
rays = R + P
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def canon(x):
    return tuple(x) if next(v for v in x if v)>0 else tuple(-t for t in x)
def perm(x,p,s):
    return canon([x[k]*t for k,t in zip(p,s)])
G = list(product(permutations(range(4)), R))
H = [tuple(R.index(perm(x,p,s)) for x in R) for p,s in G]
cols = [tuple(abs(dot(x,y))//2 for x in R) for y in rays]
cols += [tuple(int(i==j) for i in range(8)) for j in range(8)]

def solve(ids):
    # Exact elimination of the eight equations. Only independent columns.
    n=len(ids)
    M=[list(row)+[1] for row in zip(*(cols[i] for i in ids))]
    for i in range(n):
        k=next((k for k in range(i,8) if M[k][i]),None)
        if k is None:return
        M[i],M[k]=M[k],M[i]
        for j in range(8):
            if j!=i and M[j][i]:
                a,b=M[i][i],M[j][i]
                M[j]=[a*x-b*y for x,y in zip(M[j],M[i])]
                d=gcd(*M[j])
                if d>1:M[j]=[x//d for x in M[j]]
    if any(row[-1] for row in M[n:]):return
    if any(M[j][j]*M[j][-1]<=0 for j in range(n)):return
    den=lcm(*(M[j][j] for j in range(n)))
    return [den*M[j][-1]//M[j][j] for j in range(n)]

def act(S,g):
    return tuple(sorted(g[i] for i in S))
def supports():
    # Complementary pair of sparse rays alone, up to symmetry.
    yield (8,9)
    # Fix the slacks, then dense rays under their stabilizer.
    # Try every remaining signed edge subset.
    for s in range(8):
        for S in combinations(range(8),s):
            if any(act(S,g)<S for g in H):continue
            K=[g for g in H if act(S,g)==S]
            for d in range(9-s):
                for D in combinations(range(8),d):
                    if any(act(D,g)<D for g in K):continue
                    for k in range(max(0,1-d),min(6,8-s-d)+1):
                        for edges in combinations(range(6),k):
                            for signs in product((0,1),repeat=k):
                                yield D+tuple(8+2*e+b for e,b in zip(edges,signs))+tuple(20+i for i in S)
@cache
def images(v):
    return [perm(v,p,s) for p,s in G]
def orbit(C):
    return min(tuple(sorted(q)) for q in zip(*(images(v) for v in C)))
def basic():
    hist=Counter()
    pool=set()
    for ids in supports():
        hist['tried']+=1
        w=solve(ids)
        if not w: continue
        assert len({sum(t*cols[i][j] for i,t in zip(ids,w)) for j in range(8)})==1
        p=[(i,t) for i,t in zip(ids,w) if i<20]
        hist[len(p)]+=1
        d=gcd(*(t for i,t in p))
        pool.add(orbit([tuple(v*t//d for v in rays[i]) for i,t in p]))
    print('basic supports',hist,'ray configurations',Counter(map(len,pool)))
    return sorted(pool)

def merge(C):
    for i,j in combinations(range(len(C)),2):
        x,y=C[i],C[j]
        for sign in (-1,1):
            if all(sign*dot(x,r)*dot(y,r)>=0 for r in R):
                z=canon([u+sign*v for u,v in zip(x,y)])
                yield orbit([c for k,c in enumerate(C) if k not in (i,j)]+[z])

def rank(rows):
    basis=[]
    for row in rows:
        z=row
        for i,q in basis:
            if z[i]:
                z=[x*q[i]-y*z[i] for x,y in zip(z,q)]
                d=gcd(*z)
                if d>1:z=[a//d for a in z]
        if any(z):
            i=next(i for i,v in enumerate(z) if v)
            basis.append((i,z))
    return len(basis)
def test(C):
    n=len(C)
    scores=[sum(abs(dot(r,c)) for c in C) for r in R]
    bound=max(scores)
    T=[]
    for r in R:
        if sum(abs(dot(r,c)) for c in C)!=bound:continue
        for b in product(*[(1,) if dot(r,c)>0 else (-1,) if dot(r,c)<0 else (-1,1) for c in C]):
            for s in [1,-1]:
                T.append([1]+[s*x for x in r+b]+[i*j for i in r for j in b])
    return bound,len(T),rank([t[5+n:] for t in T]),rank(T)

def fan():
    # A primitive normal to every independent triple.
    def det(a,b,c):
        return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
    found=set()
    for rows in combinations(R,3):
        v=[(-1)**i*det(*(x[:i]+x[i+1:] for x in rows)) for i in range(4)]
        if any(v):
            assert all(dot(v,r)==0 for r in rows)
            found.add(canon([t//gcd(*v) for t in v]))
    assert found==set(rays) and len(found)==20

def direct(C):
    # Exhaust the 1,024 deterministic vertices, including unused settings.
    V=[]
    for a in product((-1,1),repeat=4):
        for b in product((-1,1),repeat=6):
            value=sum(b[j]*dot(a,c) for j,c in enumerate(C))
            V.append((value,[1,*a,*b]+[x*y for x in a for y in b]))
    h=max(t for t,row in V)
    tight=[row for t,row in V if t==h]
    return h,len(tight),rank(tight)

def enumerate_facets():
    fan()
    pool=basic()
    answer={}
    for n in range(8,0,-1):
        candidates=sorted({c for c in pool if len(c)==n})
        counts=[0,0]
        for c in candidates:
            b,h,r,f=test(c)
            counts[0]+=int(r==4*n)
            counts[1]+=int(f==4+5*n)
            if n<=6 and r==4*n:
                rhs,tight,dim=direct(c)
                assert rhs==b and tight==h*2**(6-n)
                if dim==34:
                    d=gcd(*(z for v in c for z in v))
                    key=(b//d,tuple(tuple(z//d for z in v) for v in c))
                    assert b%d==0 and key not in answer
                    answer[key]=tight
            if n>1:
                pool.extend(merge(c))
        print('columns',n,'candidates',len(candidates),'correlation and full facets',*counts)
    print('4 by 6 zero-marginal orbits',len(answer))
    return answer

if __name__=='__main__':
    for (b,c),t in sorted(enumerate_facets().items()):
        print('bound',b,'tight',t,'columns',c)

