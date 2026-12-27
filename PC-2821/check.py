"""Finite rational checks at n=2^k, b=log 2. Use k instead of log n in the slack, shrinkage and cutoff."""
from fractions import Fraction as F
from math import isqrt
if not __debug__: raise RuntimeError("enable assertions")
for k in [64,256,1024,4096,16384]:
    n=1<<k
    assert isqrt(k)**2==k
    q=int((2-F(1,isqrt(k)))*n/k)
    m=n+q
    assert q>0 and F(n,m) >= (1-F(1,k)+F(1,2*k*isqrt(k)))**2
    f=(1-F(1,k))**2*F(q,m)
    # d^2 >= n*q/(pi*m*k^2) and cutoff k^5/n, use pi < 4
    x=F(k**3*q,4*m)
    assert x>k*k/4
    # exp(-x) <= 2/x^2 and 1-exp(-k^5/pi) >= 1/2
    tau=4/x**2
    assert 0<tau<f/2
    gain=k*((1-tau)**2/(1-f)-1)
    density=k*((1-F(1,k))**(-2)-1)
    assert 2-F(2,isqrt(k))<gain<2<density<2+F(4,k)
    print("k",k,"scaled gain floor millionths",int(gain*10**6),
          "scaled density floor millionths",int(density*10**6))
assert F(2,4)==F(1,2)

