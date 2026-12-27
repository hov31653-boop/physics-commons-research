"""Read the original PANDA full-probability output and isolate correlation facets."""
from hashlib import sha256
import lzma
import sys
from math import gcd
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check import orbit, enumerate_facets

class Codes(dict):
    def __missing__(self,token):
        a,b=token.split(b'p')
        t=int(a+b'1') if a in (b'',b'-',b'+') else int(a)
        i=int(b)
        assert 0<=i<96
        u,v=divmod(i,24)
        x,y=divmod(v,6)
        # Linear prefilter. A nonzero image excludes zero marginal vectors.
        # Check all ten components on every zero image.
        val=t*((1 if u<2 else -1)*257**x+(1 if u%2==0 else -1)*257**(4+y))
        self[token]=val
        raw[token]=(t,i)
        return val

raw={}
tab=Codes()
def exact(terms,rhs):
    p=[0]*96
    for tok in terms:
        v,i=raw[tok]
        p[i]+=v
    A=[0]*4
    B=[0]*6
    cols=[[0]*4 for _ in B]
    for i,t in enumerate(p):
        u,v=divmod(i,24)
        x,y=divmod(v,6)
        a=1 if u<2 else -1
        b=1 if u%2==0 else -1
        A[x]+=a*t
        B[y]+=b*t
        cols[y][x]+=a*b*t
    if any(A+B):return
    d=gcd(*[v for c in cols for v in c])
    h=4*int(rhs)-sum(p)
    assert d>0 and h>0 and h%d==0
    return h//d,orbit([tuple(v//d for v in c) for c in cols if any(c)])

def scan(path):
    digest=sha256(Path(path).read_bytes()).hexdigest()
    print('archive',digest,flush=True)
    assert digest=='9b17d5f47f93b4b539f4e01a730a5074d3f9ef948b9a9a8d65aefc8e12229494'
    out=[]
    with lzma.open(path) as f:
        for line in f:
            if line.strip()==b'Reduced Inequalities:':break
        n=0
        for line in f:
            if not line.strip():continue
            terms=line.split()
            assert terms[-2]==b'<='
            rhs=terms.pop()
            terms.pop()
            n+=1
            if sum(map(tab.__getitem__,terms)):continue
            key=exact(terms,rhs)
            if key:
                print('row',n,'settings',len(key[1]),'bound',key[0],flush=True)
                out.append((n,key))
    print('total',n)
    assert n==4327233
    return out
if __name__=='__main__':
    result=scan(sys.argv[1])
    expected=enumerate_facets()
    assert len(expected)==len(result) and set(expected)=={k for n,k in result}
    for n,key in result:
        print(n,len(key[1]),key[0],expected[key])
    print('exact orbit match')

