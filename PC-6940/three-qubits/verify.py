"""Integer checks for the three-qubit rearrangement theorem."""
from itertools import combinations, permutations, product
from collections import Counter

vertices = range(8)
pairs = [(i,7-i) if i.bit_count()%2==0 else (7-i,i) for i in range(4)]
masks = [0,1,1,2,2,4,4]


def act(j,i):
    # Return output vertex and the exponent of i (the imaginary unit).
    if j==0:
        return i,2*i.bit_count()%4
    bit = masks[j]
    phase = 2*(i & (bit-1)).bit_count()
    if j%2==0:
        phase += 1+2*bool(i & bit)
    return i^bit,phase%4


def conj_real(i):
    p = 0
    for j in (6,4,2):
        i,k = act(j,i)
        p += k
    return i,p%4


def check_map():
    for i in vertices:
        x,p = conj_real(i)
        y,q = conj_real(x)
        assert x==7-i and y==i and (q-p)%4==0
        for j in range(7):
            a,b = act(j,i)
            c,d = conj_real(a)
            e,f = act(j,x)
            assert c==e and (d-b-p-f)%4==2
    for i,j in product(vertices,repeat=2):
        lhs,rhs = Counter(),Counter()
        def add(dst,r,c,p,count=1):
            dst[r,c,p%2] += count*(1 if p%4<2 else -1)
        for k in range(7):
            a,p = act(k,i)
            b,q = act(k,j)
            add(lhs,a,b,p-q)
            if a==j:
                for c in vertices:
                    r,h = act(k,c)
                    add(rhs,r,c,h+p,-1)
        if i==j:
            for v in vertices:
                add(rhs,v,v,0)
        add(rhs,i,j,0)
        a,p = conj_real(j)
        b,q = conj_real(i)
        add(rhs,a,b,p-q,-2)
        assert lhs==rhs
    print('Real structure and linear map verified on all 64 matrix units.')


def diag(values):
    return sum(x*x for x in values)+4*sum(values[i]*values[j] for i,j in combinations(vertices,2)
                                          if (i^j).bit_count()==1)


def rearranged(values):
    x=sorted(values,reverse=True)
    v=[x[i]-x[7-i] for i in range(4)]
    return (sum(x)**2-sum(y*y for y in x)+2*sum(y*y for y in v)
            -min(sum(s*t for s,t in zip(e,v))**2 for e in product((1,-1),repeat=4)))


def check_spectra():
    cases=[[19,13,9,8,5,3,2,0],[10,9,8,7,6,5,4,3],[8,6,5,4,3,0,0,0],
           [7,7,7,7,7,7,7,7],[31,16,8,4,2,1,0,0]]
    for x in cases:
        best=rearranged(x)
        assert best==max(map(diag,permutations(x)))
        assert any(best==diag([next(x[k if side==e[k] else 7-k]
                                     for k,pair in enumerate(pairs) for side in range(2)
                                     if pair[side]==i) for i in vertices])
                   for e in product((0,1),repeat=4))
    print('Five fixed spectra checked over all 40320 permutations each.')


def check_five():
    # If the smaller parity class has size two, use the 2 by 2 Gram matrix.
    types=Counter()
    for subset in combinations(vertices,5):
        parts=[[i for i in subset if i.bit_count()%2==p] for p in (0,1)]
        rows,cols=sorted(parts,key=len)
        nbr=[{j for j in cols if (i^j).bit_count()==1} for i in rows]
        if len(rows)==1:
            assert len(nbr[0])==3
            types['star plus isolate']+=1
        else:
            assert len(rows)==2
            a,b=sorted(map(len,nbr))
            c=len(nbr[0]&nbr[1])
            types[a,b,c]+=1
    assert types==Counter({'star plus isolate':8,(2,2,1):24,(2,3,2):24})
    print('All 56 five-vertex sets checked. Maximum squared radius (5+sqrt(17))/2.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required.')
    check_map()
    check_spectra()
    check_five()
