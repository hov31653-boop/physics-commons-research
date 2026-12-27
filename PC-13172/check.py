"""Exact rooted, oriented square-lattice polygon count. Python 3.10+."""
from functools import lru_cache
from collections import Counter
from itertools import combinations
import sys

# Edge label (axis,x,y): lower endpoint and positive direction.
# A pairing is a sorted tuple of sorted pairs of cut-edge labels.
CYCLE = None

def glue(P,Q,S):
    if P is CYCLE or Q is CYCLE:
        return (True,CYCLE) if P==() or Q==() else (False,None)
    # Start with the two sets of paths. Identify matching stubs of S.
    links={}
    for side,pairs in enumerate((P,Q)):
        for u,v in pairs:
            links[side,u]=(side,v)
            links[side,v]=(side,u)
    closed=0
    for e in S:
        u,v=(0,e),(1,e)
        x,y=links.pop(u),links.pop(v)
        if x==v:
            closed+=1
        else:
            links[x]=y
            links[y]=x
    if closed:
        return (closed==1 and not links),CYCLE
    return True,tuple(sorted((e,f) for (_,e),(_,f) in links.items() if e<f))

def candidates(lo,w):
    # Gap g lies after coordinate g. Central cuts have both lengths >= ceil(w/4).
    m=(w+3)//4
    K=1<<((w-2*m+1).bit_length()-1)
    return lo+m-1,K

def tests(start,K,g):
    # Half-open intervals and which half the target descends into.
    while K>1:
        h=K//2
        right=g>=start+h
        yield start,h,right
        if right: start+=h
        K=h

def count(n):
    if n<4 or n%2: return 0
    # R is a pair of (lower coordinate, number of vertices).
    # External ports are dicts from edge labels to endpoints inside R.
    def solve(R,ports,queries):
        return memo(tuple(R),tuple(sorted(ports.items())),tuple(queries))
    @lru_cache(maxsize=50000)
    def memo(R,external,Qin):
        ports=dict(external)
        queries=list(Qin)
        tab=Counter()
        if len(ports)%2 or len(ports)>2*n: return tab
        d=int(R[1][1]>R[0][1])
        lo,w=R[d]
        if w==1:
            if len(ports) in (0,2):
                used=int(bool(ports))
                mask=used*((R[0][0]==0)+2*(R[1][0]==0))
                pairs=(tuple(sorted(ports)),) if used else ()
                tab[used,mask,pairs,(0,)*len(queries)]=1
            return tab
        t,H=R[1-d]
        start,K=candidates(lo,w)
        for g in range(start,start+K):
            checks=list(tests(start,K,g))
            extra=[(d,l,l+h) for s,h,_ in checks for l in (s,s+h)]
            allq=queries+extra
            boxes=[list(R),list(R)]
            boxes[0][d]=(lo,g+1-lo)
            boxes[1][d]=(g+1,w+lo-g-1)
            old=[{},{}]
            for e,point in ports.items():
                old[int(point[d]>g)][e]=point
            line=[(0,g,b) if d==0 else (1,b,g) for b in range(t,t+H)]
            for size in range(len(old[0])%2,min(H,n//K)+1,2):
                counts=tuple(size*int(axis==d and a<=g<b) for axis,a,b in allq)
                for S in combinations(line,size):
                    sub=[]
                    for side in (0,1):
                        bound=old[side].copy()
                        for e in S:
                            point=list(e[1:])
                            point[d]+=side
                            bound[e]=tuple(point)
                        sub.append(solve(boxes[side],bound,allq))
                        if not sub[-1]: break
                    if len(sub)<2 or not sub[1]: continue
                    for (u,mask,P,A),x in sub[0].items():
                        for (v,bits,Q,B),y in sub[1].items():
                            if u+v>n: continue
                            z=tuple(i+j+k for i,j,k in zip(A,B,counts))
                            suffix=z[len(queries):]
                            if any((suffix[2*i]>suffix[2*i+1])!=right
                                   for i,(_,_,right) in enumerate(checks)): continue
                            ok,pairing=glue(P,Q,S)
                            if ok:
                                tab[u+v,mask|bits,pairing,z[:len(queries)]]+=x*y
        return tab
    result=2*n*solve([(0,n//2)]*2,{},[])[n,3,CYCLE,()]
    memo.cache_clear()
    return result

def brute(n):
    # Independent ordered walk search. Fix the first step by rotational symmetry.
    seen={(0,0),(1,0)}
    def walk(x,y,left):
        dist=abs(x)+abs(y)
        if dist>left: return 0
        if left==1: return int(dist==1)
        total=0
        for p in [(x-1,y),(x+1,y),(x,y-1),(x,y+1)]:
            if p not in seen:
                seen.add(p)
                total+=walk(*p,left-1)
                seen.remove(p)
        return total
    return 4*walk(1,0,n-1)

if __name__=='__main__':
    if len(sys.argv)>1:
        print(count(int(sys.argv[1])))
    else:
        for n in range(4,15):
            a=count(n)
            b=brute(n)
            if a!=b: raise ValueError((n,a,b))
            print(n,a,"matches ordered DFS")

