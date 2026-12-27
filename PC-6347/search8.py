from itertools import combinations
def q(i):
    return ((i& (i>>3)&7).bit_count()+(i>=64))%2
pts={i for i in range(1,256) if not q(i)}
blocks=set()
for a,b,c in combinations(sorted(pts),3):
    if a^b<b or a^b>=c:continue
    if a^c<c or b^c<c or a^b^c<c:continue
    f=frozenset((a,b,a^b,c,a^c,b^c,a^b^c))
    if len(f)==7 and f<=pts:blocks.add(f)
print(len(pts),len(blocks),flush=True)
A=frozenset(range(1,8))
B=frozenset(i*8 for i in range(1,8))
assert A in blocks and B in blocks
F=sorted(blocks,key=sorted)
bits=[sum(1<<i for i in row) for row in F]
M=[sum(1<<i for i,b in enumerate(F) if k in b) for k in range(256)]
kill=[~sum([]) for _ in F]
for i,f in enumerate(F):
    z=0
    for k in f:z|=M[k]
    kill[i]=~z
cnt=0
def search(L,U,H):
    global cnt
    cnt+=1
    if not U:
        print([sorted(F[i]) for i in L],flush=True)
        return True
    n=999
    for k in U:
        m=M[k]&H
        t=m.bit_count()
        if not t:return False
        if t<n:
            n=t;choices=m
    while choices:
        i=(choices&-choices).bit_length()-1
        if search(L+[i],U-F[i],H&kill[i]):return True
        choices^=1<<i
    return False
if __name__=='__main__':
    i,j=F.index(A),F.index(B)
    print(search([i,j],pts-A-B,kill[i]&kill[j]),cnt,flush=True)

