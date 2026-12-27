from fractions import Fraction as Q
from collections import Counter
from itertools import product

# Twice the first-coordinate displacement between bond midpoints.
def steps(i):
    out = Counter()
    for j in range(4):
        if j == i:
            continue
        for sign in (-1,1):
            out[2*sign*(j==0)] += 1
            for end in (-1,1):
                out[sign*(j==0)+end*(i==0)] += 1
    return out

u = Q(3,2)
rows = []
for i in range(4):
    a = steps(i)
    assert sum(a.values()) == 18 and a == Counter({-k:v for k,v in a.items()})
    rows.append(sum(v*u**k for k,v in a.items()))
print("weighted degrees", rows)
assert rows == [Q(19)] + [Q(685,36)]*3
q = max(rows)/20
n = 125
D = 11*n//4 - 1
bound = 288*n**8*u**(-2*D)/(1-q)
# Inscribed cube of side 3/80, pi < 4 and pair distance < 4
target_floor = 9*Q(3,80)**8*Q(1,100)**4/4**12
print("q, D", q, D)
print("display only", float(bound), float(target_floor))
assert bound < Q(1,10**99) < Q(1,10**27) < target_floor
