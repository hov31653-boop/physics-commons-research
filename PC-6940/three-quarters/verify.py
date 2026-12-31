"""Finite checks for the two high-rank theorems. Python 3.10+, standard library."""
from itertools import permutations, combinations_with_replacement


def reversal():
    # Check overlap and fixed-spectrum arithmetic on integer spectra at d=4,8.
    count = 0
    for d in (4, 8):
        for seq in combinations_with_replacement(range(4), d):
            rev = seq[::-1]
            overlap = sum(x*y for x, y in zip(seq, rev))
            assert min(sum(x*y for x, y in zip(seq, p))
                       for p in set(permutations(seq))) == overlap
            assert sum((x-y)**2 for x, y in zip(seq, rev)) == 2*(
                sum(x*x for x in seq)-overlap)
            count += 1
    return count


def mul(u, v, rad=7):
    a, b = u
    c, d = v
    return a*c+rad*b*d, a*d+b*c


def add(*terms):
    return tuple(map(sum, zip(*terms)))


def identities():
    # Pairs encode a + b sqrt(7).
    alpha = (-1, 1)
    beta = (2, 2)
    p = add((4, 0), alpha, alpha)
    q = add((4, 0), beta)
    assert mul(p, q) == add(mul((6, 0), q), mul((2, 0), p))
    diff = (3, 1)
    assert add(diff, alpha) == beta
    assert mul(beta, diff) == add(beta, mul((6, 0), diff))
    assert add(alpha, alpha, (4, 0)) == beta
    # Check characteristic polynomials at the two exact cutoffs.
    # At 3/4 the two diagonal entries are 4 and the off-diagonal square is 8.
    assert mul((0, 2), (0, 2), 2) == (8, 0)
    # At 7/8 the two entries are sqrt(7) and 6, off-diagonal square 6.
    assert mul((2, 1), (-4, 2)) == (6, 0)
    for n in range(2, 13):
        d = 2**n
        for r in range(d//2+1):
            # Trace, determinant and discriminant after multiplying by d.
            s = d-2*r
            x, y = 2*d+8*r, 8*s
            assert x+y == 10*d-8*r
            assert x*y-64*r*s == 16*d*s
            assert (x-y)**2+256*r*s == 4*(9*d*d-8*r*d+16*r*r)
            assert (9*d*d-8*r*d+16*r*r < 9*d*d) == (0 < 2*r < d)
        for r in range(d//8+1):
            # beta*(beta-alpha) times (secular left side at beta minus 1), scaled by d.
            slack = add(mul((8*r, 0), beta), mul((8*(d-2*r), 0), diff),
                        mul((-d, 0), mul(beta, diff)))
            assert slack == (4*(d-8*r), 0)


def graphs():
    count = 0
    for h, rad, weights in ((2, 2, [(0, 0), (1, 0), (0, 1)]),
                            (3, 7, [(0, 0), (2, 0), (0, 1), (3, 0)])):
        for n in range(h, 13):
            vec = [weights[(j % 2**h).bit_count()] for j in range(2**n)]
            size = 0
            for j, w in enumerate(vec):
                if w == (0, 0):
                    continue
                size += 1
                total = add(*(vec[j ^ (1 << i)] for i in range(n)))
                assert total == mul(w, (n-h, 1), rad)
            assert size == (2**h-1)*2**(n-h)
            count += 1
    return count


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Assertions required.")
    print(f'Reverse-order checks passed on {reversal()} integer spectra.')
    identities()
    print('Weighted identities, characteristic polynomials and scalar comparisons passed.')
    print(f'All {graphs()} induced-graph eigenvectors passed through n=12.')
