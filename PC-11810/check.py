"""Finite exceptions and checks of the arithmetic reduction."""
from itertools import combinations
from collections import Counter

def unique_difference(T, modulus):
    counts=Counter((x-y)%modulus for x in T for y in T if x!=y)
    return 1 in counts.values()

# Translation to contain zero suffices in Z/6.
sets=[(0,)+c for c in combinations(range(1,6),2)]
bad=[s for s in sets if not unique_difference(s,6)]
assert bad==[(0,2,4)]
print('three-subsets of Z/6 containing zero',len(sets),'without unique difference',bad)

def test(p,q):
    # Affine normalization sends any selected two distinct points to 0 and 1.
    count=0
    full=(1<<p)-1
    suffix=[1<<i for i in range(p)]
    for k in range(2,q+1):
        for tail in combinations(range(2,p),k-2):
            T=(0,1)+tail
            mask=sum(suffix[i] for i in T)
            once=twice=0
            for i in T:
                shifted=(mask>>i)|((mask<<(p-i))&full)
                twice|=once&shifted
                once|=shifted
            assert once & ~twice,T
            count+=1
    print('p',p,'q',q,'normalized supports tested',count)

test(13,5)
for prime in (29,31,37,41,43,47,53,59,61):
    test(prime,7)

for p in [2,3,5,7,11,13,17,19,23,29,31]:
    for q in [2,3,5,7,11,13]:
        if p==q:
            continue
        d=p*p*q
        assert (p*p-1)+(q-1)<d-1
        assert (p*p-1)+(p*q-1)<d-1
        # If two proper nontrivial indices can coexist and one has
        # a p^2 factor, the other is q.
        divisors=[i for i in range(2,d) if d%i==0]
        assert [(a,b) for a in divisors for b in divisors
                if d%(a*b)==0 and a%(p*p)==0]==[(p*p,q)]
print('partition budget inequalities verified on sample prime pairs')
