"""Exact directed enumeration by affine orbits. Run with Python 3.10+."""
from pathlib import Path
from fractions import Fraction
from math import isqrt

def orbit(vector):
    result = set()
    p = list(range(16))
    for _ in range(15):
        for b in range(16):
            result.add(tuple(vector[i ^ b] for i in p))
        p = [((2*i) & 15) ^ (3 if i >= 8 else 0) for i in p]
    assert p == list(range(16))
    return result

def dot(a, b):
    return sum(x*y for x,y in zip(a,b))

root = Path(__file__).resolve().parent
def read(name):
    return [tuple(map(int, line.split())) for line in
            (root / name).read_text(encoding='ascii').splitlines()]

seeds = read('seeds.txt')
groups = [orbit(v) for v in seeds]
points = sorted(set().union(*groups))
assert len(points) == sum(map(len,groups)) == 4321
assert all(len(p) == 16 and any(p) for p in points)
assert points == read('vectors.txt')
norms = [dot(v,v) for v in points]
num, den = 0, 1
total = above = equal = ties = 0
for a, group in zip(seeds,groups):
    n = dot(a,a)
    weight = len(group)
    for b, m in zip(points,norms):
        if a == b:
            continue
        total += weight
        t = dot(a,b)
        if t <= 0:
            continue
        r, s = t*t, n*m
        above += (4*r > s)*weight
        equal += (4*r == s)*weight
        if r*den > s*num:
            num,den,ties = r,s,0
            witness = (points.index(a)+1,points.index(b)+1)
        if r*den == s*num:
            ties += weight
assert total == 4321*4320 and all(v%2 == 0 for v in (above,equal,ties))
print('orbit sizes',list(map(len,groups)))
print('unordered pairs',total//2,'above half',above//2,'equal half',equal//2)
print('maximizers',ties//2,'witness rows',witness)
print('maximum cosine squared',Fraction(num,den))
scale = 10**16
k = isqrt((num*scale**2)//den)
assert k*k*den < num*scale**2 < (k+1)**2*den
print('strict cosine bounds',k,k+1,'over',scale)
assert 5000000000000000 < k < 5052508702590439

