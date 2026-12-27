# Python 3.9+. Arisue & Fujiwara, hep-lat/0209002 Table I
from fractions import Fraction as Q
from math import factorial as fac
p = 1000000007
raw = "0 3 22 375/2 1980 24044 319170 18059031/4 201010408/3 5162283633/5 16397040750 266958797382 4437596650548 525549581866326/7 6448284363491202/5 179577198475709847/8 395251648062268272 21093662188820520521/3 126225408651399082182 4569217533196761997785/2 291591287110968623857940/7 8410722262379235048686604/11 14120314204713719766888210".split()
assert len(raw)==23
def unit_log(k,full,N):
    v=max(4-k,k%2) if not full else max(2-k,k%2)
    a=[]
    for i in range(N+1):
        m=k+v+2*i
        assert m<=46 and m%2==0
        c=Q(raw[m//2-1])+(Q(3,m) if full else 0)
        c*=fac(m)//fac(m-k)
        a.append(c.numerator*pow(c.denominator,-1,p)%p)
    b=[0]
    for i in range(1,N+1):
        b.append((i*a[i]-sum(a[i-j]*b[j] for j in range(1,i)))*pow(a[0],-1,p)%p)
    return b[1:]
def determinant(A):
    n=len(A)
    assert all(len(row)==n for row in A)
    d=1
    for i in range(n):
        j=next(j for j in range(i,n) if A[j][i])
        if j!=i:
            A[j],A[i]=A[i],A[j]
            d=-d
        d=d*A[i][i]%p
        for row in A[i+1:]:
            f=row[i]*pow(A[i][i],-1,p)%p
            for h in range(i,n):
                row[h]=(row[h]-f*A[i][h])%p
    return d
for r,s,signs in [(14,0,[1]),(8,8,[1,-1]),(13,0,[1,-1]),(7,7,[1,-1])]:
    n=r+1+s+len(signs)
    rows=[unit_log(k,False,n) for k in range(r+1)]
    rows.extend(unit_log(k,True,n) for k in range(1,s+1))
    rows.extend([(-c**i)%p for i in range(1,n+1)] for c in signs)
    print(r,s,signs,n,determinant(rows))

# Independently compare with rational coefficients of the formal logarithm
def direct(k,full,N):
    v=max((2 if full else 4)-k,k%2)
    u=[]
    for i in range(N+1):
        m=k+v+2*i
        u.append((Q(raw[m//2-1])+(Q(3,m) if full else 0))*(fac(m)//fac(m-k)))
    h=[Q(0)]+[x/u[0] for x in u[1:]]
    power=[Q(1)]+[Q(0)]*N
    log=[Q(0)]*(N+1)
    for j in range(1,N+1):
        power=[sum(power[i-l]*h[l] for l in range(i+1)) for i in range(N+1)]
        for i in range(j,N+1):
            log[i]+=Q((-1)**(j+1),j)*power[i]
    return [i*x.numerator*pow(x.denominator,-1,p)%p for i,x in enumerate(log) if i]
for r,s,n in [(14,0,16),(8,8,19)]:
    for full,ks in [(False,range(r+1)),(True,range(1,s+1))]:
        for k in ks:
            assert direct(k,full,n)==unit_log(k,full,n)
print("Rational log expansion agrees for both main matrices.")
