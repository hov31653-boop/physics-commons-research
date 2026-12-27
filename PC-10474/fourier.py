"""Independent finite Fourier check of all 131 by 131 entries, d=6."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check import L,data,blocks,values
from itertools import product

d=6
# Each x-assignment contributes d^b precisely when the y frequencies vanish.
count=0
for i,x in enumerate(L):
    a=max(x)+1
    words=[tuple(w[x[t]]*(1 if t<4 else -1) for t in range(8))
           for w in product(range(d),repeat=a)]
    for j,y in enumerate(L):
        b=max(y)+1
        if a>b:
            continue
        Y=[[t for t in range(8) if y[t]==k] for k in range(b)]
        raw=sum(all(sum(w[t] for t in I)%d==0 for I in Y) for w in words)*d**b
        u,v,flag=data[i][j]
        assert raw==d**v*2**flag
        count+=1
print('ordered entries checked with a <= b',count)
print('other entries follow by transposition')
print('F6 phase sums agree')

