"""Finite checks for PC-90298. Python >=3.10, standard library, no -O."""
from itertools import combinations, product
from functools import reduce
from operator import xor

if not __debug__:
    raise RuntimeError("enable assertions")


def span(gens):
    out = {0}
    for v in gens:
        out |= {x ^ v for x in out}
    return out


def anti(a, b):
    return ((a & (b >> 9)) ^ (b & (a >> 9))).bit_count() % 2


def real(a):
    return not ((a & (a >> 9)).bit_count() % 2)


def weight(a):
    return ((a | (a >> 9)) & 511).bit_count()


# Yu and Qian #3484, row 0. Integer labels are X + 512 Z.
sites = [(0, 0, 0)] + [s for s in [(2,4,6), (2,5,7), (3,4,7), (3,5,6)]
                       for _ in range(2)]
H = [sum(((b >> k & 1) << i) + ((a >> k & 1) << (9+i))
         for i, (a,b,_) in enumerate(sites)) for k in range(3)]
F = [30, 52224, 52254]
L = 52344
D = [6, 3072, 3078]
Dp = [96, 12288, 12312]
E = [10, 17408, 66690]
Ep = [160, 69632, 20520]
basis = H + F[:2] + [L] + D[:2]
assert len(span(basis)) == 256
assert all(real(b) and not (b & 513) for b in basis)
assert not any(anti(a,b) for a,b in combinations(basis,2))
assert reduce(xor, F) == reduce(xor, D) == 0
hspan = span(H)


def cls(a):
    return min(a ^ h for h in hspan)


groups = [[] for _ in range(8)]
for site, triple in enumerate(sites):
    for axis, s in zip([1,512,513], triple):
        a = axis << site
        assert sum(anti(a,h) << k for k,h in enumerate(H)) == s
        groups[s].append(a)

low = set()
quad = []
for errors in groups[2:]:
    assert len(errors) == 4
    assert not any(anti(a,b) for a,b in combinations(errors,2))
    assert len(span(H + [x ^ errors[0] for x in errors[1:]])) == 64
    low.update(cls(a ^ b) for a,b in combinations(errors,2))
    quad.append(cls(reduce(xor, errors)))
assert sorted(quad) == sorted([cls(f) for f in F]*2)
assert len(low) == 36 and all(min(weight(a^h) for h in hspan)==2 for a in low)
print("checks", H, "independent diagonal generators", len(basis))

used = set()
for i,(f,d,b,e,g) in enumerate(zip(F,D,Dp,E,Ep)):
    transverse = F[[2,2,1][i]]
    assert transverse != f and d ^ b ^ L ^ transverse in hspan
    assert not anti(e,g) and real(e ^ g)
    for op in (e,g):
        assert not (op & 513) and all(not anti(op,h) for h in H)
        assert anti(op,L) and not anti(op,d) and not anti(op,b)
        assert [anti(op,x) for x in F] == [j!=i for j in range(3)]
    assert [anti(e ^ g,x) for x in D] == [j!=i for j in range(3)]
    labels = {cls(a ^ t) for a in [d,b,e,g,e ^ d,g ^ b] for t in [0,f]}
    assert len(labels)==12 and labels <= low
    used |= labels
    print("direction",i+1,"transverse F",F.index(transverse)+1,
          "pair-localized labels",len(labels))
assert used == low
print("zero-compression labels covered",len(used))

# Independent check of the case counts from elementary rank inequalities.
# In the no-five branch use only r, pair dimensions and triple
# submodularity. This relaxation can admit unrealizable rank functions.
V = range(4)
edges = list(combinations(V,2))
patterns = set()
for r in product(range(2,5), repeat=4):
    if sum(r)<13 or tuple(sorted(r))!=r:
        continue
    for values in product(*(range(min(r[a],r[b])-1) for a,b in edges)):
        j = dict(zip(edges,values))
        def overlap(a,b):
            return j[tuple(sorted((a,b)))]
        def upper(t):
            a,b,c=t
            sub = sorted([overlap(a,b),overlap(b,c),overlap(c,a)])
            return sum(r[i] for i in t)-sum(sub[1:])
        m = min(upper(t) for t in combinations(V,3))
        if m<10:
            continue
        if r[0]==2:
            assert r==(2,4,4,4) and not any(values)
        elif m>=11:
            assert r in [(3,4,4,4),(4,4,4,4)]
            assert all(sum(overlap(a,b) for b in V if b!=a)<=1 for a in V)
            if r[0]==3:
                assert not any(values)
            patterns.add((r,sum(values)))
print("triple rank >=11, no five, possible (ranks, total pair overlap)")
for x in sorted(patterns):
    print(x)
assert patterns == {((3,4,4,4),0)} | {((4,4,4,4), t) for t in range(3)}
assert [(a,b,c) for a,b,c in product(range(4), repeat=3)
        if min(a+b,b+c,a+c)>=6] == [(3,3,3)]

# Sharpness control from Yu, Chen, Lai, Oh, arXiv:0704.2122, Eq. (2).
def mask(s):
    return sum(1 << (int(x)-1) for x in s)


words = {mask(s) for s in ["","267","459","2368","3589","23456789",
                           "147","1246","1579","1234678","1345789","1235689"]}
checks = [mask(s) for s in ["26","59","38"]]
assert len(words)==12 and len(span(checks))==8
assert all((w & c).bit_count()%2 == 0 for w in words for c in checks)
def adj(x):
    return ((x<<1 | x>>8) ^ (x>>1 | x<<8)) & 511
tested = 0
for a in range(1,1<<18):
    if weight(a)<=2:
        shift = (a>>9) ^ adj(a & 511)
        assert words.isdisjoint({w ^ shift for w in words})
        tested += 1
assert tested==351 and {w&1 for w in words}=={0,1}
assert weight(1 + (adj(1)<<9))==3
print("nine-cycle control", len(words),"words,",tested,"nonidentity errors,",
      len(checks),"independent scalar checks, distance 3")
