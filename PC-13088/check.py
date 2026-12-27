"""Exact small-instance tests for the minimum-cardinality UPB result."""
from itertools import product
from collections import Counter
from math import comb

def cyclic(n):
    # Root n, other labels in Z/n. First edge in each color is radial.
    return [[(n,c)] + [((c-i)%n,(c+i)%n) for i in range(1,(n+1)//2)]
            for c in range(n)]

def xor7():
    return [[(0,c)]+[(x,x^c) for x in range(1,8) if x<(x^c)] for c in range(1,8)]

def tree(edges):
    labels=list(range(len(edges)+1))
    for a,b in edges:
        u,v=labels[a],labels[b]
        if u==v:
            return False
        labels=[u if t==v else t for t in labels]
    return True

def check(F):
    n=len(F)
    V=set(range(n+1))
    assert all({x for e in row for x in e}==V for row in F)
    assert len({tuple(sorted(e)) for row in F for e in row})==comb(n+1,2)
    names=[row[0][1] for row in F]
    found=Counter()
    for choice in product(*F):
        if tree(choice):
            found[tuple(k for k in range(n) if choice[k]!=F[k][0])]+=1
    # All attainable patterns, including the optional odd ones.
    for mask in product((0,1),repeat=n):
        S=tuple(i for i,b in enumerate(mask) if b)
        U={names[i] for i in S}
        closed=bool(S) and all(not ((a in U) ^ (b in U))
                               for i in S for a,b in F[i][1:])
        assert (S in found)==(not closed)
        if len(S)%2==0:
            assert S in found
    print('sites',n,'trees',sum(found.values()),'patterns',len(found),
          'even patterns',2**(n-1))

def det(A):
    # Bareiss elimination with row swaps
    B=[row[:] for row in A]
    prev=sign=1
    for k in range(len(B)-1):
        p=next((i for i in range(k,len(B)) if B[i][k]),None)
        if p is None:return 0
        if k!=p:
            B[k],B[p]=B[p],B[k]
            sign=-sign
        for i in range(k+1,len(B)):
            for j in range(k+1,len(B)):
                v=B[k][k]*B[i][j]-B[i][k]*B[k][j]
                assert v%prev==0
                B[i][j]=v//prev
        prev=B[k][k]
    return sign*B[-1][-1]

def tournament_test():
    F=cyclic(5)
    tight=nonzero=0
    for bits in product((0,1),repeat=15):
        A=[[0]*5 for _ in range(6)]
        losers=set()
        for i,M in enumerate(F):
            for j,e in enumerate(M):
                v=e[bits[3*i+j]]
                losers.add(v)
                A[v][i]=(1,2,-3)[j]
        assert not any(map(sum,zip(*A)))
        d=det(A[:-1])
        if len(losers)<6:
            assert d==0
            tight+=1
        elif d:
            nonzero+=1
    assert tight==6*2**10 and nonzero>0
    print('five-site assignments',2**15,'tight',tight,'nonzero minors',nonzero)

def three_sites():
    rows=[]
    for bits in product((-1,1),repeat=6):
        losses={e[int(bits[2*i+j]>0)] for i,M in enumerate(cyclic(3))
                for j,e in enumerate(M)}
        if len(losses)<4:
            rows.append([x*y*z for x in (1,*bits[:2]) for y in (1,*bits[2:4])
                         for z in (1,*bits[4:])])
    from fractions import Fraction
    basis={}
    for v in rows:
        v=list(map(Fraction,v))
        for i,q in basis.items():
            v=[a-v[i]*b for a,b in zip(v,q)]
        if any(v):
            i=next(j for j,t in enumerate(v) if t)
            basis[i]=[a/v[i] for a in v]
    assert len(basis)==26
    print('three-site augmented rank',len(basis),'of',27)

if __name__=='__main__':
    # The tree test works for n=3, but weight independence does not.
    for n in [3,5,7]:check(cyclic(n))
    check(xor7())
    three_sites()
    tournament_test()
