"""Finite certificates for PC-6940. Python 3.10+, no dependencies."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations

PAIRS = tuple(combinations(range(3), 2))


def sign(t):
    return (-1) ** sum(t[i] > t[j] for i, j in PAIRS)


def nonzero(col):
    return {t: a for t, a in col.items() if a}


def grouped(t, n):
    # Apply the permutation-invariant sum before antisymmetrizing.
    out = defaultdict(int)
    for i, j in PAIRS:
        diff = t[i] ^ t[j]
        out[t] += (-1) ** diff.bit_count()
        for l in range(n):
            if diff & (1 << l):
                w = list(t)
                w[i] ^= 1 << l
                w[j] ^= 1 << l
                if len(set(w)) == 3:
                    phase = (-1) ** (diff & ((1 << l) - 1)).bit_count()
                    out[tuple(sorted(w))] += 2 * phase * sign(w)
    return nonzero(out)


def pauli(a, n):
    # For each generator return output label and phase exponent modulo four.
    yield a, 2 * a.bit_count()
    for l in range(n):
        phase = 2 * (a & ((1 << l) - 1)).bit_count()
        yield a ^ (1 << l), phase
        yield a ^ (1 << l), phase + 1 + 2 * ((a >> l) & 1)


def direct(t, table):
    # Expand all six signed inputs. Read just the sorted output coefficient.
    out = defaultdict(int)
    for w in permutations(t):
        s = sign(w)
        for i, j in PAIRS:
            for (u, a), (v, b) in zip(table[w[i]], table[w[j]]):
                y = list(w)
                y[i], y[j] = u, v
                if y[0] < y[1] < y[2]:
                    assert (a + b) % 2 == 0
                    out[tuple(y)] += s * (-1) ** ((a + b) // 2)
    return nonzero(out)


def wedge(n):
    table = [list(pauli(a, n)) for a in range(2**n)]
    g = {t: grouped(t, n) for t in combinations(range(2**n), 3)}
    for t, col in g.items():
        assert col == direct(t, table)
        residual = defaultdict(int)
        residual[t] -= 45
        for u, a in col.items():
            assert g[u].get(t) == a
            residual[u] -= 4 * a
            for v, b in g[u].items():
                residual[v] += a * b
        assert not nonzero(residual)
    print(f"n={n}, {len(g)} columns, both constructions agree, G^2-4G-45I=0")


def scalar():
    r = F(141421, 50000)
    assert 0 < r and r*r < 8
    for c in [F(10, 13), F(2, 3)]:
        a = 4*r*(r+1) - (4-c)**2
        b = -4*r*(1+c) - 8*(4-c)
        d = 4*r*r - 16
        assert a > 0
        print("c =", c, "a =", a)
        if c == F(10, 13):
            assert 4*a*d - b*b > 0
            print("4ad-b^2 =", 4*a*d - b*b)
        else:
            s = F(21, 25)
            assert 2*a*s + b > 0 and a*s*s + b*s + d > 0
            print("p'(21/25) =", 2*a*s+b, "p(21/25) =", a*s*s+b*s+d)


def lower():
    # Pairs represent a + b sqrt(2). Check adjacency eigenvectors.
    for v, mu in [({0: (0, 1), 1: (1, 0), 2: (1, 0)}, (0, 1)),
                  ({j: (1, 0) for j in range(4)}, (2, 0))]:
        for i, (a, b) in v.items():
            nbr = [v[j] for j in v if (i ^ j).bit_count() == 1]
            assert tuple(map(sum, zip(*nbr))) == (a*mu[0]+2*b*mu[1], a*mu[1]+b*mu[0])
        assert sum(a*a + 2*b*b for a, b in v.values()) == 4
        assert all(a*b == 0 for a, b in v.values())
    print("Path and square witnesses verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")
    for n in (2, 3, 4):
        wedge(n)
    scalar()
    lower()
