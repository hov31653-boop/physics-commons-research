"""Integer proof of monomial-orbit dual feasibility through total degree nine."""
from itertools import product, permutations
from collections import Counter

def canon(p):
    d={}
    return tuple(d.setdefault(i,len(d)) for i in p)

def labels(r):
    return sorted({canon(a+b) for a in product(range(r),repeat=r)
                   if a==canon(a) for b in permutations(a)},key=lambda x:(max(x),x))
r=4
L=labels(r)
S=list(permutations(range(r)))
perms=[a+tuple(h+r for h in b) for a,b in product(S,S)]
perms+= [p[r:]+p[:r] for p in perms]
D={v:i for i,v in enumerate(L)}
acts=[[D[canon(tuple(x[j] for j in p))] for x in L] for p in perms]

def orbits(group):
    d={}
    for i in range(len(L)):
        d.setdefault(min(g[i] for g in group),[]).append(i)
    return list(d.values())

blocks=[orbits([g for g in acts if g[o[0]]==o[0]]) for o in orbits(acts)]
print('patterns',len(L),'stabilizer dimensions',list(map(len,blocks)))

def entry(x,y):
    a,b=max(x)+1,max(y)+1
    comp=list(range(a+b))
    mat=[[0]*b for _ in range(a)]
    for pos,(i,j) in enumerate(zip(x,y)):
        u,v=comp[i],comp[j+a]
        comp=[u if k==v else k for k in comp]
        mat[i][j]+=1 if pos<r else -1
    gram=len(set(comp))
    # Evaluate the raw phase sum as d^power times (1 or the parameter).
    power=0
    while mat and mat[0]:
        for transpose in range(2):
            k=next((i for i,row in enumerate(mat) if sum(map(abs,row))<=2),None)
            if k is not None:
                break
            mat=list(map(list,zip(*mat)))
        if k is None:
            assert len(mat)==len(mat[0])==2
            assert abs(mat[0][0])==2
            return gram,power+3,1
        row=mat.pop(k)
        power+=1
        if not mat:
            return gram,power+len(row)-int(any(row)),0
        if any(row):
            i,j=sorted((row.index(1),row.index(-1)))
            for u in mat:
                u[i]+=u[j]
                u.pop(j)
    raise AssertionError('unexpected empty matrix')

data=[[entry(x,y) for y in L] for x in L]
assert all(data[i][j]==data[j][i] for i,j in product(range(len(L)),repeat=2))
print('entry types (join size, power, parameter flag)',sorted(Counter(e for row in data for e in row).items()))
def coeff(A):
    # elementary symmetric functions via matrix recurrence
    n=len(A)
    B=[[int(i==j) for j in range(n)] for i in range(n)]
    ans=[]
    for k in range(1,n+1):
        C=[[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
        x=sum(C[i][i] for i in range(n))
        assert x%k==0
        x//=k
        ans.append(x)
        if all(C[i][j]==x*(i==j) for i in range(n) for j in range(n)):break
        B=[[x*(i==j)-C[i][j] for j in range(n)] for i in range(n)]
    return ans+[0]*(n-len(ans))

def values(B,d,g):
    # Restriction to functions constant on each stabilizer orbit.
    mat=[[sum(d**(u+1)+d**(v-2)*(g if flag else 1)
              for u,v,flag in (data[I[0]][j] for j in J)) for J in B] for I in B]
    return coeff(mat)

def certify(B,high):
    n=len(B)
    V=[values(B,d,d if high else 1) for d in range(5,5+6*n+1)]
    total=positive=0
    for col in zip(*V):
        col=list(col)
        while col:
            assert col[0]>=0
            total+=1
            positive+=int(col[0]>0)
            col=[b-a for a,b in zip(col,col[1:])]
    print('dimension',n,'endpoint',('d' if high else '1'),
          'positive',positive,'nonnegative',total,flush=True)

if __name__=='__main__':
    assert len(L)==131
    assert all(2<=v<=8 and v+flag<=8 for row in data for u,v,flag in row)
    for d,g in [(2,2),(3,1),(4,4)]:
        assert all(min(values(B,d,g))>=0 for B in blocks)
        print('small case',d,g,'passed')
    for high in [False,True]:
        for B in blocks:
            certify(B,high)
    print('all degree-eight compression checks passed')
