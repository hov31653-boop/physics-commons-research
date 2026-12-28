"""Exact PC-90331 order checks. Python 3.9+, standard library."""
from pathlib import Path
from collections import Counter
from itertools import product

n = 8
base = Path(__file__).resolve().parent


def need(ok, why):
    if not ok:
        raise ValueError(why)


def read(name, m):
    data = [int(x)-1 for x in (base / name).read_text().split()]
    need(sorted(data) == list(range(2*n**m)), "bad file permutation")
    return data


def coords(v, m):
    return (v // n**m, tuple(v // n**i % n for i in range(m)))


def slab_order():
    first = [coords(v, 3) for v in read("slab.txt", 3)]
    def emit(c, x, y, z, w):
        return c*n**4 + w*n**3 + z*n**2 + y%n*n + x%n
    for c, (x, y, z) in first:
        yield emit(c, x, y, z, 0)
    for w in range(1, n-1):
        for z in range(n):
            if z == 0:
                for y, c, x in product(range(n), (1, 0), range(n)):
                    yield emit(c, x, y, z, w)
            elif z == n-1:
                for y, c, x in product(reversed(range(n)), (0, 1), range(n)):
                    yield emit(1-c, -x, -y, z, w)
            else:
                for c, y, x in product((1, 0), range(n), range(n)):
                    yield emit(c, x, y, z, w)
    for c, (x, y, z) in reversed(first):
        yield emit(c, x, y, z, n-1)


def check(order):
    N = n**4
    need(sorted(order) == list(range(2*N)), "bad full permutation")
    rank = {v: i for i, v in enumerate(order)}
    # Count all edges once from conjugate vertices with integer strides.
    incoming = [0]*(2*N)
    for v in range(N):
        for s in (0, 1, n, n*n, n**3):
            w = v+N+s
            if s and v//s % n == n-1:
                w -= n*s
            incoming[v if rank[v] > rank[w] else w] += 1
    # Independently toggle named wires on a tuple-coordinate frontier.
    wires = set()
    score = 0
    for v in order:
        c, r = coords(v, 4)
        earlier = 0
        for i in range(5):
            start = list(r)
            if c and i < 4:
                start[i] = (start[i]-1) % n
            edge = (tuple(start), i)
            if edge in wires:
                earlier += 1
                wires.remove(edge)
            else:
                wires.add(edge)
        need(earlier == incoming[v], "endpoint discrepancy")
        score += min(earlier, 5-earlier)
    need(not wires and sum(incoming) == 5*N, "edge count")
    h = Counter(incoming)
    low, high = 2*h[0]+h[1], h[4]+2*h[5]
    need(score == 4*N-low-high, "cost discrepancy")
    print("histogram", [h[i] for i in range(6)], "deficits", low, high,
          "twice exponent", score)
    return score, incoming


if __name__ == "__main__":
    print("Interleaved")
    full = read("order.txt", 4)
    score, _ = check(full)
    need(score == 16130, "full score")
    print("Contiguous slabs")
    slabs = list(slab_order())
    score, counts = check(slabs)
    need(score == 16094, "slab score")
    for w in range(n):
        h = Counter(counts[v] for v in slabs[w*1024:(w+1)*1024])
        cost = (2*h[0]+h[1], h[4]+2*h[5])
        need(cost == ((96, 1) if w == 0 else (1, 96) if w == 7 else (8, 8)),
             "wrong per-slab cost")
        print("slab", w, "deficits", *cost)
    try:
        check(full[:-1]+[full[0]])
    except ValueError as exc:
        need(str(exc) == "bad full permutation", "unexpected failure")
    else:
        raise ValueError("accepted repeated label")
    print("Duplicate rejected. Both certificates verified.")
