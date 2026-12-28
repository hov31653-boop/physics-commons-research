"""PC-90177. Binary translation checks over F2. Python standard library."""
from itertools import combinations, permutations, product
from collections import Counter
from fractions import Fraction

def require(ok):
    if not ok:
        raise ArithmeticError("check failed")

def perm(basis):
    f = [0]
    for u in basis:
        if u in f:
            return
        f += [u^i for i in f]
    return f

def rank(rows):
    piv = {}
    for x in rows:
        while x:
            j = x.bit_length()
            if j not in piv:
                piv[j] = x
                break
            x ^= piv[j]
    return len(piv)

def count(rows, r):
    def dfs(start, space):
        if len(space) == 1 << r:
            return 1
        return sum(dfs(j+1, space | {rows[j]^x for x in space})
                   for j in range(start,16) if rows[j] not in space)
    return dfs(0,{0})

def check():
    # Orbit under translations and invertible linear changes on four bits.
    # Elementary row additions generate GL(4,2) by binary elimination.
    maps = [[x^(1<<j) for x in range(16)] for j in range(4)]
    for j,k in permutations(range(4),2):
        b = [1<<i for i in range(4)]
        b[j] ^= 1<<k
        maps.append(perm(b))
    seen = set()
    tally = Counter()
    for m in range(65536):
        if m in seen:
            continue
        S = [i for i in range(16) if m>>i&1]
        todo = [m]
        seen.add(m)
        size = 0
        while todo:
            z = todo.pop()
            size += 1
            support = [i for i in range(16) if z>>i&1]
            for f in maps:
                t = sum(1<<f[i] for i in support)
                if t not in seen:
                    seen.add(t)
                    todo.append(t)
        rows = [sum(1<<(i^a) for i in S) for a in range(16)]
        r = rank(rows)
        h = len(set(rows))
        b = count(rows,r)
        w = 0
        for i in S:
            w ^= i
        if len(S)%2:
            require(r == 16)
        else:
            require((r == 8) == bool(w))
            if r == 8 and h == 8:
                require(rows[w] == rows[0])
            if r == 8 and h != 8:
                require(h == 16 and b > 768)
            if r == 6:
                require(b == 4032)
            if r == 4:
                require(h == 4 or b > 288)
        tally[r,h,b] += size
    require(len(seen) == 65536)
    print("rank, distinct rows, number of bases -> supports")
    for data,v in sorted(tally.items()):
        print(data,v)
    require(Fraction(33,17)**8 > 192)
    require(Fraction(33,9)**4 > 144)
    require(Fraction(8,1)**8 > 48*(4+Fraction(60,255))**8)
    require(4032*3 > 384*28)
    require(Fraction(56**2,256) > 12)
    # Unbalanced parallel pair in one off-axis frame.
    ratios = set()
    for x,y in product((1,3,5),repeat=2):
        if x != y and x+y <= 6:
            ratios.add(Fraction(abs(x-y),x+y))
    require(ratios == {Fraction(1,2),Fraction(2,3)})
    print("All finite checks passed")

if __name__ == "__main__":
    check()
