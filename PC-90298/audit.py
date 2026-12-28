"""Direct action on eight occupied qubits, independent of the quotient tests."""
from itertools import product
if not __debug__:
    raise RuntimeError("enable assertions")

# Real monomial representatives X^x Z^z, dropping site 1.
# Overall phases are irrelevant. Masks from the row-0 table.
def act(label, vec):
    assert not (label & 513)
    x,z = (label & 511) >> 1, label >> 10
    return {a ^ x: (-v if (a & z).bit_count() & 1 else v) for a,v in vec.items()}


def canonical(v):
    s = v[min(v)]
    assert abs(s) == 1
    return tuple(sorted((x, s*y) for x,y in v.items())), s


gens = [246168,261120,510,30,52224,52344,6,3072]
# Split the computational basis by the eight real commuting involutions.
# Intermediate vectors have equal-magnitude nonzero components.
vectors = {}
for n in range(256):
    pool = {(): {n:1}}
    for g in gens:
        new = {}
        for tags,v in pool.items():
            w = act(g, v)
            for s in (-1,1):
                a = {x:v.get(x,0)+s*w.get(x,0) for x in v.keys()|w.keys()}
                a = {x:y for x,y in a.items() if y}
                if a:
                    scale = abs(next(iter(a.values())))
                    assert all(abs(y)==scale for y in a.values())
                    new[tags+(s,)] = {x:y//scale for x,y in a.items()}
        pool = new
    for tags,v in pool.items():
        val = canonical(v)[0]
        assert vectors.setdefault(tags,val)==val
assert len(vectors)==len(set(vectors.values()))==256
where = {v:k for k,v in vectors.items()}


def step(op,tags):
    w,sgn = canonical(act(op,dict(vectors[tags])))
    return where[w],sgn


def eig(op,tags):
    dest,s = step(op,tags)
    assert dest==tags
    return s


F = [30,52224,52254]
D = [6,3072,3078]
count = 0
for i,(dp,e,g) in enumerate([(96,10,160),(12288,17408,69632),(12312,66690,20520)]):
    for t in vectors:
        for bit,gen in enumerate(gens):
            assert eig(gen,t)==t[bit]
        u,_ = step(e,t)
        v,_ = step(g,t)
        assert t[:3]==u[:3]==v[:3] and u[3:6]==v[3:6]
        assert t[5]==-u[5]
        assert [eig(f,t)==eig(f,u) for f in F]==[i==j for j in range(3)]
        assert eig(D[i],t)==eig(D[i],u)==eig(D[i],v)
        assert eig(dp,t)==eig(dp,u)==eig(dp,v)
        # The ratio of the selectors is constant inside a sign and
        # reverses between neighbors at fixed sign of L.
        for sign in (-1,1):
            for x,y in product((-1,1), repeat=2):
                for sector,orientation in ((t,1),(u,-1)):
                    w=sector[:5]+(sign,x,y)
                    assert eig(dp,w)*eig(D[i],w)==orientation*sign*t[5]*eig(dp,t)*eig(D[i],t)
        z,s1 = step(e,t)
        m,s2 = step(g,z)
        z2,s3 = step(e,m)
        back,s4 = step(g,z2)
        assert t[:6]==m[:6] and back==t and s1*s2==s3*s4
        assert [eig(d,t)==eig(d,m) for d in D]==[i==j for j in range(3)]
        count += 1
print("joint lines",len(vectors),"check sign choices",len({t[:3] for t in vectors}))
print("direct tests of neighbor, selectors and symmetric swap",count)
