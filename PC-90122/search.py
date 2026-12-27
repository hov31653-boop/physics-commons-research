"""Optional floating-point discovery run. The certificate uses check.py only."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from itertools import combinations
D=range(16)
rows=[]
for i,j in combinations(D,2):
 for a,b in [(2,2),(-2,-2),(2,-2),(-2,2)]:
  r=np.zeros(16,dtype=int)
  r[i],r[j]=a,b
  rows.append(r)
for a in range(1,16):
 for b in range(2):
  H=[i for i in D if (i&a).bit_count()%2==b]
  for k in (1,3,5,7):
   for neg in combinations(H,k):
    r=np.zeros(16,dtype=int)
    r[H]=1
    r[list(neg)]=-1
    rows.append(r)
rows.append(np.ones(16,dtype=int))
A=np.array(rows)
B=A.copy()

# Multiply by z modulo z^4 + z + 1.
def M(i):return ((2*i)&15)^(3 if i>=8 else 0)
lookup={v.tobytes():i for i,v in enumerate(A)}

def sym(gens):
 """Identify row-coordinate slots related by the affine action."""
 parent=np.arange(A.size).reshape(A.shape)
 for f in gens:
  p=np.array([f(i) for i in D])
  rowmap=np.array([lookup[v.tobytes()] for v in A[:,p]])
  pmap=16*rowmap[:,None]+np.argsort(p)
  while True:
   q=parent.ravel()[pmap]
   if (parent==q).all():break
   h=np.minimum(q,parent)
   np.minimum.at(parent.ravel(),np.maximum(q,parent),h)
   while not np.array_equal(parent,parent.ravel()[parent]):parent[:]=parent.ravel()[parent]
 _,ids,mult=np.unique(parent,return_inverse=True,return_counts=True)
 ids=ids.reshape(A.shape)
 x0=np.bincount(ids.ravel(),weights=B.ravel())/mult
 reps=np.unique(ids.min(axis=1),return_index=True)[1]
 print('reps',reps,'nvars',len(x0),'initerr',np.max(abs(x0[ids]-B)))
 # Screen by initial angles and group identical dot-product patterns.
 # This is heuristic. Verification does not discard any pairs.
 norm=A/np.linalg.norm(A,axis=1)[:,None]
 dots=norm[reps]@norm.T
 ii,jj=np.where((dots>.36)&(dots<.99))
 ii=reps[ii]
 u,v=ids[ii],ids[jj]
 pair=np.sort(np.minimum(u,v)*len(x0)+np.maximum(u,v),axis=1)
 _,keep=np.unique(pair,axis=0,return_index=True)
 u=u[keep];v=v[keep]
 print('constraints',len(u))
 return x0,ids,reps,u,v
gens=[lambda i,b=b:i^b for b in (1,2,4,8)]+[M]
x,ids,reps,u,v=sym(gens)

def calc(x,u,v):
 """Cosines and the two gradients before accumulating shared variables."""
 a=x[u]; b=x[v];aa=(a*a).sum(1);bb=(b*b).sum(1);ab=(aa*bb)**-.5
 f=(a*b).sum(1)*ab
 return f,b*ab[:,None]-a*(f/aa)[:,None],a*ab[:,None]-b*(f/bb)[:,None]

from scipy.optimize import minimize
def cons(z):
 f,g,h=calc(z[:-1],u,v)
 j=np.zeros((len(f),len(z)))
 ind=np.arange(len(f))[:,None]
 np.add.at(j,(ind,u),-g)
 np.add.at(j,(ind,v),-h)
 j[:,-1]=1
 return z[-1]-f,j
def opt(x):
 z=np.r_[x,calc(x,u,v)[0].max()]
 ans=minimize(lambda z:z[-1],z,method='SLSQP',jac=lambda z:np.eye(1,len(z),len(z)-1)[0],constraints={'type':'ineq','fun':lambda z:cons(z)[0],'jac':lambda z:cons(z)[1]},options=dict(ftol=1e-13,maxiter=100))
 y=ans.x[:-1]
 print(ans.message,ans.nit,ans.fun,calc(y,u,v)[0].max(),abs(x-y).max())
 return y
for seed in [4]:
 rng=np.random.default_rng(seed)
 y=opt(x+.018*rng.normal(size=x.size))
 np.savetxt('candidate_seeds.txt',np.rint(y[ids[reps]]*10**12).astype(np.int64),fmt='%d')

