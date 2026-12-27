"""Finite checks for PC-13171, with no third-party packages."""
from itertools import combinations, product
from math import comb
if not __debug__: raise RuntimeError("assertions required")

def strip(p,q):
    # Every triangulation has p+q+1 cross edges including top and bottom.
    edges=list(product(range(p+1),range(q+1)))
    return sum(all(a[1]<=b[1] for a,b in zip(E,E[1:]))
               for E in combinations(edges,p+q+1))

for p in range(1,4):
    for q in range(1,5):
        assert strip(p,q)==comb(p+q,p)
print("12 width-one checks passed")

def det(A):
    prev=1
    for k in range(len(A)-1):
        pivot=A[k][k]
        assert pivot
        for i in range(k+1,len(A)):
            for j in range(k+1,len(A)):
                v=pivot*A[i][j]-A[i][k]*A[k][j]
                assert v%prev==0
                A[i][j]=v//prev
        prev=pivot
    return A[-1][-1]

for h in range(1,13):
    d=2*h
    A=[[comb(d+i+j,h)**2 for i in range(d+1)] for j in range(d+1)]
    assert det(A)==(-1)**(d*(d+1)//2)*comb(d,h)**(d+1)
print("12 determinant checks passed")

# Smaller admissible geometry n=9,H=1 also has disjoint bands.
n=9
vec=list(product(range(3),repeat=n//2))
def entry(x,y):
    gaps=[1 if j%2==0 or j==n else 1+x[j//2]+y[j//2] for j in range(n+1)]
    return prod_int(comb(p+q,p) for p,q in zip(gaps,gaps[1:]))
def prod_int(it):
    a=1
    for x in it: a*=x
    return a

p=101
piv={}
for x in vec:
    row=[entry(x,y)%p for y in vec]
    for j,v in enumerate(row):
        if not v: continue
        if j not in piv:
            piv[j]=[z*pow(v,-1,p)%p for z in row]
            break
        row=[(z-v*w)%p for z,w in zip(row,piv[j])]
assert len(piv)==len(vec)
print("n=9, H=1 middle matrix rank modulo 101:",len(piv))

