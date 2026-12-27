"""Direct integer verification. No dependence on the construction."""
from itertools import combinations
from pathlib import Path
import sys

def inner(x,y):
    # sum conjugate(x_i)*y_i
    w=i=j=k=0
    for (a,b,c,d),(e,f,g,h) in zip(x,y):
        w+=a*e+b*f+c*g+d*h
        i+=a*f-b*e-c*h+d*g
        j+=a*g+b*h-c*e-d*f
        k+=a*h-b*g+c*f-d*e
    return w*w+i*i+j*j+k*k

def check(path,d):
    rays=[]
    norms=[]
    for line in Path(path).read_text(encoding='ascii').splitlines():
        v=list(map(int,line.split()))
        assert len(v)==4*d and any(v)
        x=[v[i:i+4] for i in range(0,4*d,4)]
        norms.append(sum(a*a for a in v))
        rays.append(x)
    assert len(rays)==(2*d+1)*d
    within=across=0
    for i,j in combinations(range(len(rays)),2):
        z=inner(rays[i],rays[j])
        if i//d==j//d:
            assert z==0,(i,j,z)
            within+=1
        else:
            assert d*z==norms[i]*norms[j],(i,j,z)
            across+=1
    print('dimension',d,'bases',2*d+1,'rays',len(rays))
    print('raw squared norms',sorted(set(norms)))
    print('orthogonal pairs',within,'unbiased pairs',across)
    print('all exact comparisons passed')

if __name__=='__main__':
    if len(sys.argv)==1:
        check(Path(__file__).with_name('d8.txt'),8)
    else:
        check(sys.argv[1],int(sys.argv[2]))

