"""Optional comparison without the mod-19 change of variables. Run python crosscheck.py."""
from check import rank, require
import numpy as np
from itertools import combinations_with_replacement as combinations

def generators(p,a,i,w):
    def poly(t,h):
        return ((1+t+t**2+h*t**3-h*t**4)%p,(1+h*t-h*t**2-t**3+h*t**4)%p)
    mode=[]
    for k in range(5):
        t=a*pow(w,k,p)%p
        P,Q=poly(t,i)
        R,S=poly(pow(t,-1,p),-i)
        require((P*R+Q*S)%p==10)
        mode.append((P,Q,R,S))
        if k:
            yield 0,1,[(k+5,k,1),(k,k+5,-1),(5,0,-1),(0,5,1)]
        yield 0,-1,[(k,k,R*S%p),(k+5,k+5,P*Q%p)]
    for b in (0,1):
        for d in range(5):
            row=[]
            for k in range(5):
                l=(k-d)%5
                P,Q,R,S=mode[k]
                T,_,_,V=mode[l]
                left=[R,Q] if b else [1,0]
                right=[V,-T] if b else [0,-1]
                for x in range(2):
                    for y in range(2):
                        z=left[x]*right[y]%p
                        if z:
                            row.append((k+5*x,l+5*y,z))
                            if not d:row.append((l+5*y,k+5*x,z))
            yield d,-1,row

def matrix(p,a,i,w):
    C=list(combinations(range(10),3))
    D=list(combinations(range(10),2))
    index={(x,y):j for j,(x,y) in enumerate((x,y) for x in C for y in C if x<y and (sum(x)-sum(y))%5==0)}
    A=np.zeros((8085,len(index)),dtype=np.float64)
    j=0
    for d,sgn,terms in generators(p,a,i,w):
        for m in D:
            for n in D:
                if (sum(m)-sum(n)+d)%5:continue
                if d==0 and (m>n or (m==n and sgn<0)):continue
                for u,v,h in terms:
                    x=tuple(sorted(m+(u,)))
                    y=tuple(sorted(n+(v,)))
                    if x<y:A[j,index[x,y]]+=h
                    if x>y:A[j,index[y,x]]-=h
                j+=1
    require(j==len(A))
    A %= p
    return A

if __name__ == "__main__":
    require(9**2 % 41 == 40 and 10**5 % 41 == 1)
    for a in (1,-1,9,-9):
        A = matrix(41,a,9,10)
        r = rank(A,41)
        print("mod 41, a =",a,"shape",A.shape,"rank",r,flush=True)
        require(r == 4730)
        del A
