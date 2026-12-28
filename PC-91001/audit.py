"""Cross-check by sparse polynomial multiplication and row pivoting."""
from pathlib import Path
import runpy
from math import comb

src = runpy.run_path(str(Path(__file__).with_name("check.py")))
coeff = src["A"]


def multiply(f, g, p):
    out = {}
    for i, x in f.items():
        for j, y in g.items():
            if i+j <= 26:
                out[i+j] = (out.get(i+j, 0) + x*y) % p
    return out


def row_rank(d, r, h, shift, p):
    # Add one variable at a time and enumerate its exponent.
    polys = [(0, {0: 1})]
    for j in range(r):
        jet = {i: a * pow(i, shift+j, p) % p
               for i, a in enumerate(coeff) if a}
        more = []
        for degree, f in polys:
            for k in range(degree+1, d+1):
                f = multiply(f, jet, p)
                more.append((k, f))
        polys.extend(more)
    rows = [[f.get(n-a, 0) for a in range(h+1) for _, f in polys]
            for n in range(27)]
    width = len(rows[0])
    if width != comb(r+d, d)*(h+1):
        raise ValueError("monomial count")
    rank = 0
    for j in range(width):
        u = next((i for i in range(rank, 27) if rows[i][j]), None)
        if u is None:
            continue
        rows[rank], rows[u] = rows[u], rows[rank]
        pivot = rows[rank]
        for i in range(rank+1, 27):
            row = rows[i]
            z = row[j]
            if z:
                for k in range(j, width):
                    row[k] = (pivot[j]*row[k] - z*pivot[k]) % p
        rank += 1
    return rank


count = 0
for d, pairs in src["families"].items():
    for r, h in pairs:
        for s in range(112):
            ranks = []
            for p in (113, 29):
                rank = row_rank(d, r, h, s, p)
                if rank != src["column_rank"](d, r, h, s, p):
                    raise ArithmeticError((d, r, h, s, p))
                ranks.append(rank)
            if max(ranks) != (h+1)*comb(d+r, d):
                raise ArithmeticError("unresolved")
            count += 1
if count != 2016:
    raise ArithmeticError("coverage")
print(count*2, "ranks agree across both implementations; all cases covered")
