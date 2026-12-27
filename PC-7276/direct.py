"""Check the raw PANDA coordinate convention independently by evaluation."""
import sys
import lzma
from itertools import product
from collections import Counter

def parse(line):
    *terms,op,rhs=line.split()
    row=[0]*96
    for t in terms:
        a,b=t.split('p')
        row[int(b)]+=int(a+'1' if a in ('+','-','') else a)
    return row,int(rhs)

points=[]
for a in product((0,1),repeat=4):
    for b in product((0,1),repeat=6):
        points.append([24*(2*a[i]+b[j])+6*i+j for i in range(4) for j in range(6)])
def histogram(line):
    row,rhs=parse(line)
    return Counter(rhs-sum(row[i] for i in p) for p in points)

expected={2:512,55:160,188:192,318:128,10713:104,10822:80,14864:96,15419:88,15443:76,35474:128,224493:64}
with lzma.open(sys.argv[1],'rt') as f:
    eq=0
    for line in f:
        if line.strip()=='Reduced Inequalities:':break
        if '=' in line:
            assert histogram(line)=={0:1024}
            eq+=1
    assert eq==62
    print(eq,'equations verified on',len(points),'assignments')
    n=0
    for line in f:
        if not line.strip():continue
        n+=1
        if n in expected:
            h=histogram(line)
            assert min(h)==0 and h[0]==expected[n]
            print(n,h[0])
        if n==max(expected):break
    assert n==max(expected)
