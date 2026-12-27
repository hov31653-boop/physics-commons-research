"""Exact arithmetic checks of the one-sided symmetry argument, Python 3.10+."""
from fractions import Fraction as Q
from itertools import product

# The complete family has 90 unit rays in dimension nine.
N, d = 90, 9
assert N + 10*9*9*9*Q(1,81) == 4*(d*(d+1)//2)
purity = Q(3*3**2 + 3**2*3,N)
assert purity == Q(3,5)

# For simple local spectrum there are no fixed rays.
# Squared trace is a rational algebraic integer, so it is integral.
simple = [(b,Q(1-b,9)) for b in range(11)
          if 1-b >= 0 and (1-b)%9 == 0]
assert simple == [(1,0)]
print('simple spectrum (fixed bases, squared local trace)',simple)
fixed = [b for b in range(11) if 3*b+10-b==18]
assert fixed == [4]
print('reflection fixed bases',fixed[0],'fixed rays',3*fixed[0])

# Exhaust orbit sizes of the two putative small subgroups.
v4 = []
for a,b,c,d0 in product(range(6),repeat=4):
    # No common fixed basis. Each two-point orbit is fixed by exactly
    # one of the three nonidentity elements. Four-point orbits are free.
    if 2*(a+b+c)+4*d0 == 10 and [2*a,2*b,2*c]==[4,4,4]:
        v4.append((a,b,c,d0))
assert not v4
nine = [(a,b,c) for a,b,c in product(range(11),range(4),range(2))
        if a+3*b+9*c==10 and 8*a+2*3*b==8]
assert nine==[(1,0,1)]
print('V4 orbit patterns',v4,'order-nine orbits (1,3,9)',nine)

# Check projection constants for a moved basis of the reflection.
mass=(1-Q(1,3))/2
assert 9*mass==3
assert (Q(1,3)/2/mass)**2 == Q(1,4)
print('projected frame mass',mass,'squared overlap',Q(1,4))

# Independent finite model of the S3 action (not a MUB).
import itertools
perms=list(itertools.permutations(range(3)))
reflections=[p for p in perms if sum(i==p[i] for i in range(3))==1]
assert len(reflections)==3
assert all(sum(p[i]==j for p in reflections)==1
           for i,j in product(range(3),repeat=2))
# The sum of the three permutation matrices is 3 times the
# projector onto the all-ones direction.
dist={Q(1,3):9, (1+2*Q(1,3))/3:27, (2*Q(1,3))/3:54}
assert sum(dist.values())==90
assert sum(v*k for v,k in dist.items())==30
assert sum(v*v*k for v,k in dist.items())==12
print('S3 invariant-line probabilities',sorted(dist.items()))
# The common nonzero Schmidt eigenvalues for rank two have gap sqrt(1/5).
assert 2*purity-1==Q(1,5)
# Squared diagonal entries of the transition between the two B bases.
assert Q(1,3)*Q(2,3)*(1-Q(1,10))==(1-purity)/2
print('S3 paired-basis diagonal squares',Q(1,10))
