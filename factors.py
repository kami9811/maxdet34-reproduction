"""Grouped binary column feasibility for exact square candidates."""
from blocks import here,mat
from fractions import Fraction as F
from itertools import product,islice
from functools import cache
from math import prod
from collections import Counter
from flint import nmod_mat
from scipy.optimize import linprog
import numpy as np
import sys,json
def ray(row,limit):
 s,det,A,B,Z=row;t=34-s;x=mat(s,A);y=mat(t,B);G=[r+[0]*t for r in x]+[[0]*s+r for r in y]
 for i,j,w in Z:G[i][s+j]=G[s+j][i]=w
 p=next(q for q in (1000003,1000033,1000039,1000081)if det%q)
 H=nmod_mat(G,p)
 assert int(H.det())==(det*65536)**2%p
 I=H.inv();n=34;groups=[]
 for i in range(n):
  for a in groups:
   j=a[0]
   if all(G[i][v]==G[j][v]for v in range(n) if v not in (i,j)):
    a.append(i);break
  else:groups.append([i])
 groups.sort(key=lambda h:(len(h),h));sizes=list(map(len,groups));v=len(sizes);reps=[z[0]for z in groups]
 K=np.array([[int(I[i,j])for j in reps]for i in reps],dtype=np.int64);const=0
 for i,g in enumerate(groups):
  if len(g)>1:
   o=int(I[g[0],g[1]]);const+=len(g)*(K[i,i]-o);K[i,i]=o
 data=[range(-j,j+1,2)for j in sizes];data[0]=[y for y in data[0]if y>=0]
 if prod(map(len,data))>limit:return 'large',prod(map(len,data)),sizes
 it=product(*data);cols=[];coords=[(i,j)for i in range(v)for j in range(i+1)]
 target=np.array([2*sum(G[a][b]for a in groups[i]for b in groups[j])for i,j in coords],dtype=np.int64)
 while True:
  raw=list(islice(it,10000))
  if not raw:break
  a=np.asarray(raw,dtype=np.int64);ok=np.sum((a@K)*a,axis=1)%p==(2-const)%p
  if np.any(ok):
   h=a[ok];cols.append(np.column_stack([h[:,i]*h[:,j]for i,j in coords]))
 if not cols:return 'empty',None,sizes
 V=34*np.unique(np.concatenate(cols,axis=0),axis=0)-target
 for i in range(V.shape[1]):
  if min(V[:,i])>0:return 'sep',[[i,1]],sizes
  if max(V[:,i])<0:return 'sep',[[i,-1]],sizes
 lp=linprog(np.zeros(len(coords)),A_ub=-V,b_ub=-np.ones(len(V)),bounds=(None,None),method='highs')
 if lp.success:
  for k in (100,10000,10**6,10**8):
   w=np.array([int(round(z*k))for z in lp.x],dtype=object)
   if min(V@w)>0:return 'sep',[[i,int(j)]for i,j in enumerate(w)if j],sizes
 return 'survives',len(V),sizes
def run(th,limit,prefix='r'):
 w=here/(prefix+str(th).replace('/','-'));ct=Counter();good=[]
 with (w/'outcomes.jsonl').open('w')as f:
  for i,l in enumerate((w/'grams.jsonl').read_text().splitlines()):
   q=json.loads(l);tag,data,sizes=ray(q,limit);ct[tag]+=1
   if tag in ('large','survives'):good.append((i,q[0],q[1],tag,data,sizes))
   print(json.dumps([i,tag,data],separators=(',',':')),file=f)
   if i%500==499:print(i+1,ct,flush=True)
 print('complete',ct,'remaining',len(good));print(good[:100])
if __name__=='__main__':run(F(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 30000000,sys.argv[3] if len(sys.argv)>3 else "r")
