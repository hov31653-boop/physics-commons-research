"""Input from DelicateNorman/ising-cold-pressure theta.json at 5ae6f33."""
from itertools import combinations_with_replacement
from math import comb
A=[0,0,0,3,0,15,-21,105,-264,939,-2805,9339,-29541,97305,-315483,1040898,-3420072,11334750,-37561215,125083479,-417047265,1394940858,-4673018955,15690650715,-52765533261,177763026765,-599714754171]
families={1:[(1,12),(2,8),(3,5),(4,4),(5,3),(8,2),(12,1)],
          2:[(1,8),(2,3),(3,1),(5,0)],3:[(1,5),(2,1),(3,0)],
          4:[(1,4)],5:[(1,3),(2,0)],8:[(1,2)]}
def full(d,r,h,s,p):
    jets=[[a*pow(i,s+k,p)%p for i,a in enumerate(A)] for k in range(r)]
    piv={}
    for degree in range(d+1):
        for indices in combinations_with_replacement(range(r),degree):
            u=[1]+[0]*26
            for k in indices:
                u=[sum(u[i-j]*jets[k][j] for j in range(3,i+1))%p for i in range(27)]
            for a in range(h+1):
                v=[0]*a+u[:27-a]
                for i,c in enumerate(v):
                    if not c: continue
                    if i not in piv:
                        inv=pow(c,-1,p)
                        piv[i]=[x*inv%p for x in v]
                        break
                    v=[(x-c*y)%p for x,y in zip(v,piv[i])]
                else: return False
    return len(piv)==(h+1)*comb(r+d,d)
for d,pairs in families.items():
    for r,h in pairs:
        bad=[s for s in range(112) if not full(d,r,h,s,113)]
        left=[s for s in bad if not full(d,r,h,s,29)]
        print(d,r,h,len(bad),left)

