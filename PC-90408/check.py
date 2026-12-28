"""PC-90408. Python 3.10+ with NumPy. Use -I and assertions.
Based on the graph conventions and cited logical-sector reductions of
D. Titov (#3772 and #4698). All enumeration and arithmetic here are local.
"""
from itertools import product, combinations, permutations
from collections import Counter, defaultdict
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions are required")

V=list(product(range(3),repeat=4))

def sp4():
    vecs=np.array(V,dtype=np.int16)
    form=(vecs[:,:2]@vecs[:,2:].T-vecs[:,2:]@vecs[:,:2].T)%3
    trans=[]
    for i in range(1,81):
        for j in np.flatnonzero(form[i]==1):
            ortho=np.flatnonzero((form[i]==0)&(form[j]==0))
            for k in ortho[1:]:
                for l in ortho[form[k,ortho]==1]:
                    trans.append((i,k,j,l))
    assert len(trans)==51840
    A=vecs[np.array(trans)]
    return ((vecs@A)%3@np.array([27,9,3,1])).astype(np.uint8)

def epmul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c-b*d

def conj(x):
    return x[0]-x[1],-x[1]

def rot(x,r):
    a,b=x
    return ((a,b),(-b,a-b),(b-a,-a))[r%3]

def expvec(kind):
    z=[(3,0),(0,0),(0,0)]*2
    z+=[(0,0),(3,0),(0,0)] if kind==0 else [(kind,2*kind)]*3
    values=[]
    for a,b,c,d in V:
        terms=[rot(epmul(z[3*i+j],conj(z[3*((i+a)%3)+(j+b)%3])),i*c+j*d+2*(a*c+b*d)) for i,j in product(range(3),repeat=2)]
        value=tuple(sum(row) for row in zip(*terms))
        assert all(t%9==0 for t in value)
        values.append(tuple(t//9 for t in value))
    assert values[0]==(3,0)
    return values

def search(keys):
    transforms=sp4()
    phases=np.array(V)@np.array(V).T%3
    ans={k:set() for k in keys}
    for kind in (0,1,-1):
        base=expvec(kind)
        nz=np.array([x!=(0,0) for x in base])
        assert int((~nz).sum())==(20 if kind==0 else 32)
        for key in keys:
            F=keys[key]
            if len(F)>16:continue
            good=transforms[~nz[transforms[:,F]].any(axis=1)]
            if not len(good):continue
            seen=set()
            for g in good:
                vals=tuple(base[k] for k in g)
                if vals in seen:continue
                ans[key].add(vals)
                seen.update(tuple(rot(t,i) for t,i in zip(vals,row)) for row in phases)
            assert len(seen)%81==0
    return ans
n=7

def vec(s): return tuple(map(int,s))

def plus(x,y,a=1): return tuple((b+a*c)%3 for b,c in zip(x,y))

def dot(x,y): return sum(a*b for a,b in zip(x,y))%3

def neg(x): return tuple(-i%3 for i in x)

def make(s):
    G=tuple(vec(s[-i:]+s[:-i]) for i in range(n))
    low=defaultdict(list)
    loc={}
    for h in (1,2,3):
        for sites in combinations(range(n),h):
            for vals in product(range(1,9),repeat=h):
                a=[0]*7
                c=(0,)*7
                for i,v in zip(sites,vals):
                    a[i]=v//3
                    c=plus(c,G[i],-a[i])
                    c=c[:i]+((c[i]+v%3)%3,)+c[i+1:]
                low[c].append(tuple(a))
                if h==1:loc[c]=tuple(a)
    assert len(low)==2186 and (0,)*7 not in low
    assert sum(map(len,low.values()))==7*8+21*64+35*512
    return G,low,loc

def mask(x,y,low,loc):
    F=set();J=set()
    for i,j in ((1,0),(0,1),(1,1),(1,2)):
        c=plus(tuple(t*i for t in x),y,j)
        for a in low[c]:
            lab=(i,j,-dot(a,x)%3,-dot(a,y)%3)
            F.add(lab)
            if a==loc.get(c): J.add(lab)
    return F,J

def reps(G,low):
    # identify planes under cyclic permutation and Clifford lift of multiplier 3
    R=sorted(c for c in low if c<neg(c))
    ids={x:i for i,t in enumerate(R) for x in (t,neg(t))}
    m=2 if G[0][1] else 1
    def g(t):
        v=tuple(t[(5*i)%7] for i in range(7))
        return tuple((m*c-dot(row,v))%3 for c,row in zip(v,G))
    # The physical map (a,b)->(P b, P(2a+m b)) preserves the graph.
    def P(t):return tuple(t[(5*i)%7] for i in range(7))
    def apply(t):return tuple(dot(r,t) for r in G)
    for i in range(7):
        e=tuple(int(j==i) for j in range(7))
        assert apply(P(apply(e)))==P(plus(neg(e),apply(e),m))
    A=[ids[t[1:]+t[:1]] for t in R]
    B=[ids[g(t)] for t in R]
    seen=set()
    for i,x in enumerate(R):
        for j in range(i+1,len(R)):
            if (i,j) in seen:continue
            y=R[j]
            k=ids[plus(x,y)];l=ids[plus(x,y,-1)]
            if min(k,l)<=j:continue
            orb=[(i,j,k,l)]
            seen.add((i,j))
            for o in orb:
                for perm in A,B:
                    t=tuple(sorted(perm[z] for z in o))
                    if t[:2] not in seen:
                        seen.add(t[:2]);orb.append(t)
            yield x,y,len(orb)
    assert len(seen)==99463


def planes():
    keys={}
    for label in ['0110011','0022220']:
        G,low,loc=make(label)
        for x,y,t in reps(G,low):
            F,J=mask(x,y,low,loc)
            if len(F)>16 or len(J)>1: continue
            key=(label,''.join(map(str,x)),''.join(map(str,y)),t)
            keys[key]=[V.index(v) for v in F]
    return keys
prime=103 if "--second" in sys.argv else 1009
assert all(prime%i for i in range(2,32))
root=next(i for i in range(2,prime) if i**3%prime==1)
roots=np.array([1,root,root**2%prime],dtype=np.int64)

def reconstruct(vals):
    # Use the column and row of an unnormalized density matrix
    rho=np.zeros((9,9),dtype=np.int64)
    for (a,b,c,d),(u,v) in zip(V,vals):
        for i,j in product(range(3),repeat=2):
            rho[3*((i-a)%3)+(j-b)%3,3*i+j]+=(u+v*root)*roots[(2*(a*c+b*d)-i*c-j*d)%3]
    rho%=prime
    assert np.trace(rho)%prime==27 and not ((rho@rho-27*rho)%prime).any()
    t=np.flatnonzero(rho.diagonal())[0]
    assert not ((np.outer(rho[:,t],rho[t])-rho[t,t]*rho)%prime).any()
    return rho[:,t],rho[t]

def prepare(key):
    label,x,y,_=key
    x,y=vec(x),vec(y)
    G,low,loc=make(label)
    low[(0,)*7].append((0,)*7)
    B=[plus(tuple(a*k for a in x),y,l) for k,l in product(range(3),repeat=2)]
    idx={t:j for j,t in enumerate(B)}
    unseen=set(low)
    blocks=[]
    while unseen:
        c0=min(unseen)
        cols=[]
        for b in B:
            c=plus(c0,b)
            unseen.remove(c)
            for a in low[c]:
                cols.append((idx[b],dot(a,x),dot(a,y),dot(a,c0)))
        blocks.append(sorted(set(cols)))
    assert len(blocks)==243
    M=np.zeros((243,max(map(len,blocks)),4),dtype=np.int64)
    extra=np.zeros(M.shape[:2],dtype=np.int64)
    for i,block in enumerate(blocks):
        M[i,:len(block)]=block
        extra[i,:len(block)]=1
    sh,u,v,k=[s[...,None] for s in M.transpose(2,0,1)]
    i,j=np.indices((3,3)).reshape(2,9)
    ip,jp=(i+sh//3)%3,(j+sh%3)%3
    im,jm=(i-sh//3)%3,(j-sh%3)%3
    return 3*ip+jp,3*im+jm,roots[(k-u*i-v*j)%3]*extra[...,None],roots[(-u*im-v*jm)%3]*extra[...,None]

def ranks(data,vals):
    z,b=reconstruct(vals)
    ip,im,K,L=data
    buf=np.concatenate([b[ip]*K,z[im]*L],axis=2)%prime
    B,n,d=buf.shape
    # Each chosen pivot row becomes zero after elimination, so it is
    # unavailable at later pivots. Vectorize column elimination across all syndrome blocks.
    rank=np.zeros(B,dtype=int)
    for j in range(d):
        alive=buf[:,:,j]!=0
        rows=np.flatnonzero(alive.any(axis=1))
        piv=alive[rows].argmax(axis=1)
        p=buf[rows,piv,j:].copy()
        c=buf[rows,:,j,None].copy()
        buf[rows,:,j:]=(buf[rows,:,j:]*p[:,None,:1]-c*p[:,None,:])%prime
        rank[rows]+=1
    assert int(rank.sum())==4317
    return tuple(int(np.count_nonzero(rank==k)) for k in (18,17,16,15))


def tensor(key):
    label,x,y,_=key
    x,y=vec(x),vec(y)
    G=tuple(vec(label[-i:]+label[:-i]) for i in range(7))
    idx={plus(tuple(a*k for a in x),y,l):(k,l) for k,l in product(range(3),repeat=2)}
    for sites in combinations(range(7),4):
        cells=[]
        for vals in product(range(1,9),repeat=4):
            a=[0]*7
            b=[0]*7
            for i,v in zip(sites,vals):a[i],b[i]=divmod(v,3)
            ga=tuple(dot(row,a) for row in G)
            c=plus(b,ga,-1)
            if c not in idx:continue
            k,l=idx[c]
            u,v=-dot(a,x)%3,-dot(a,y)%3
            r=(2*dot(a,ga)-dot(a,b)-2*(k*u+l*v))%3
            cells.append((vals,V.index((k,l,u,v)),r))
        yield cells



def erank(M):
    n=len(M)
    k=0
    for j in range(len(M[0])):
        i=next((i for i in range(k,n) if any(M[i][j])),None)
        if i is None:continue
        M[i],M[k]=M[k],M[i]
        for r in range(k+1,n):
            p,q=M[k][j],M[r][j]
            if not any(q):continue
            for t in range(j,len(M[r])):
                a,b=epmul(p,M[r][t])
                c,d=epmul(q,M[k][t])
                M[r][t]=(a-c,b-d)
        k+=1
    return k


def signatures(cells,v):
    sig=[]
    for entries in cells:
        vals=[(t,rot(v[i],r)) for t,i,r in entries if any(v[i])]
        row=[]
        for j in range(4):
            u=sorted(set(t[j] for t,a in vals))
            c=sorted(set(t[:j]+t[j+1:] for t,a in vals))
            A=[[(0,0)]*len(c) for _ in u]
            for t,val in vals:
                A[u.index(t[j])][c.index(t[:j]+t[j+1:])]=val
            row.append(erank(A))
        sig.append(tuple(row))
    return tuple(sig)

def orbit(sig):
    ss=list(combinations(range(7),4))
    def relabel(P):
        out=[]
        for s in ss:
            order=[P[i] for i in s]
            t=tuple(sorted(order))
            r=sig[ss.index(t)]
            out.append(tuple(r[t.index(i)] for i in order))
        return tuple(out)
    return {relabel(p) for p in permutations(range(7))}


def evaluate(z):
    out=[]
    for a,b,c,d in V:
        terms=[rot(epmul(z[3*i+j],conj(z[3*((i+a)%3)+(j+b)%3])),i*c+j*d+2*(a*c+b*d)) for i,j in product(range(3),repeat=2)]
        out.append(tuple(sum(row) for row in zip(*terms)))
    return out


def explicit():
    key=('0110011','0000012','1000200',21)
    z=[(1,0),(0,1),(3,1),(0,1),(-2,0),(0,-2),(1,0),(-2,-3),(-1,-1)]
    ev=evaluate(z)
    assert ev[0]==(27,0)
    # Direct verification on graph slots for every small physical label.
    G,low,_=make(key[0])
    x,y=vec(key[1]),vec(key[2])
    coeff={plus(tuple(i*t for t in x),y,j):z[3*i+j]
           for i,j in product(range(3),repeat=2)}
    assert len(coeff)==9
    for c,labels in low.items():
        if c not in coeff:continue
        for a in labels:
            terms=[rot(epmul(amp,conj(coeff[plus(t,c)])),-dot(t,a))
                   for t,amp in coeff.items()]
            assert tuple(sum(v) for v in zip(*terms))==(0,0)
    print("explicit ray: squared norm before normalization = 27,",
          "all 19320 small nonidentity labels vanish")
    sig=signatures(list(tensor(key)),ev)
    hist=Counter(tuple(sorted(s)) for s in sig)
    assert hist=={(2,2,2,2):2,(2,6,6,6):6,(6,6,8,8):24,(8,8,8,8):3}
    assert len(orbit(sig))==420
    print("indexed signatures: 420, histogram:",sorted(hist.items()))
    assert all(r%9==0 for pair in ev for r in pair)
    vals=[(a//9,b//9) for a,b in ev]
    hist=ranks(prepare(key),vals)
    assert hist==(192,45,6,0)
    print("explicit nullity histogram:",hist)


def whole_sector():
    masks=planes()
    sols=search(masks)
    count=Counter()
    for k,s in sols.items():
        if not s:continue
        data=prepare(k)
        hist=Counter(ranks(data,v) for v in sorted(s))
        print(k,"forbidden:",len(masks[k]),"records:",len(s),
              "nullity histograms:",sorted(hist.items()))
        count.update(hist)
    assert count=={(192,45,6,0):8,(198,36,6,3):80}
    print("all",sum(count.values()),"sector records have tangent dimension 57")

if __name__=="__main__":
    print("rank modulus:",prime)
    explicit()
    if "--witness-only" not in sys.argv:
        whole_sector()
