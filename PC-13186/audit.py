"""Exact integer row reduction, with no parity splitting or modular arithmetic."""
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
import runpy

data = runpy.run_path(str(Path(__file__).with_name("check.py")))["data"]
f = [Fraction(0)]*48
f[2:47:2] = map(Fraction, data)
scale = lcm(*(a.denominator for a in f))
base = [int(a*scale) for a in f]


def exact_rank(r, d):
    length = 48-r
    derivative = base
    cols = []
    for k in range(r+1):
        for j in range(d+1):
            cols.append(([0]*j + derivative)[:length])
        derivative = [i*v for i, v in enumerate(derivative) if i]
    rows = list(zip(*cols))
    rank = 0
    for j in range(len(cols)):
        i = next((i for i in range(rank, length) if rows[i][j]), None)
        if i is None:
            continue
        rows[rank], rows[i] = rows[i], rows[rank]
        lead = rows[rank]
        for i in range(rank+1, length):
            v = rows[i]
            if v[j]:
                w = [lead[j]*x-v[j]*y for x,y in zip(v,lead)]
                divisor = gcd(*w) or 1
                rows[i] = [x//divisor for x in w]
        rank += 1
    return rank


print("order degree rows columns rank_over_Q")
for r,d in [(3,10),(4,7),(5,6),(6,5),(7,4),(8,3),(11,2)]:
    rank = exact_rank(r,d)
    print(r, d, 48-r, (r+1)*(d+1), rank)
    if rank != (r+1)*(d+1):
        raise ArithmeticError((r,d))
