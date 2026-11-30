"""Simultaneous binary row-and-column moment tests across exact candidate dual Grams."""
from blocks import here,mat
from flint import nmod_mat
from itertools import product,islice
from functools import cache
from collections import defaultdict,Counter
from fractions import Fraction as F
import numpy as np,json,sys
def data(row,p=1000003):
 s,det,A,B,Z=row;t=34-s;G=[r+[0]*t for r in mat(s,A)]+[[0]*s+r for r in mat(t,B)]
 for i,j,w in Z:G[i][s+j]=G[s+j][i]=w
 P=nmod_mat(G,p);H=P.inv();K=nmod_mat([[(a-16*(i==j))%p for j,a in enumerate(r)]for i,r in enumerate(G)],p)
 cols=list(map(int,K.charpoly().coeffs()))
 sig=tuple(cols);Id=nmod_mat([[int(i==j)for j in range(34)]for i in range(34)],p)
 # Powers through the minimal polynomial give all one-coordinate spectral measures.
 basis=[Id]
 rank=1
 for j in range(1,14):
  M=basis[-1]*K;stack=nmod_mat([[int(a[i,j])for i in range(34)for j in range(i+1)]for a in basis+[M]],p)
  if stack.rank()<=rank:break
  basis.append(M);rank+=1
 target=[tuple(int((2*P*M)[i,i])for M in basis[1:])for i in range(34)]
 groups=[]
 for i in range(34):
  for g in groups:
   j=g[0]
   if all(G[i][v]==G[j][v]for v in range(34)if v not in(i,j)):g.append(i);break
  else:groups.append([i])
 groups.sort(key=lambda x:(len(x),x));ix=[g[0]for g in groups]
 def compress(M):
  C=np.array([[int(M[i,j])for j in ix]for i in ix],dtype=np.int64);h=0
  for i,g in enumerate(groups):
   if len(g)>1:
    x=int(M[g[0],g[1]]);h+=len(g)*(C[i,i]-x);C[i,i]=x
  return C,h%p
 return s,sig,target,groups,[compress(x)for x in [H]+basis[1:]]
def avail(groups,forms,p=1000003):
 s=list(map(len,groups));pool=[list(range(-m,m+1,2))for m in s];pool[0]=[v for v in pool[0]if v>=0]
 it=product(*pool);out=set()
 while True:
  b=list(islice(it,8192))
  if not b:break
  a=np.array(b,dtype=np.int64);M,c=forms[0]
  ok=(np.sum((a@M)*a,axis=1)+c)%p==2
  if not np.any(ok):continue
  a=a[ok];keys=[(np.sum((a@M)*a,axis=1)+c)%p for M,c in forms[1:]]
  keys.append(((34-a.sum(axis=1))//2)%2)
  out.update(tuple(i)for i in np.column_stack(keys).tolist())
 return out
def go(row,prefix):
 th=F(row);w=here/(prefix+str(th).replace('/','-'));rr=[json.loads(u)for u in (w/'grams.jsonl').read_text().splitlines()]
 idx=[j for j,tg,v in map(json.loads,(w/'outcomes.jsonl').read_text().splitlines()) if tg=='survives']
 by=defaultdict(list);records={}
 for i in idx:
  s,sig,t,g,forms=data(rr[i]);A=avail(g,forms);records[i]=(s,t,A);by[sig].append(i)
 def permits(i,j):
  s,target,_=records[i];_,_,allowed=records[j]
  return any(all(x+((n>=s)^c,)in allowed for n,x in enumerate(target))for c in (0,1))
 sol=[]
 for ix in by.values():
  for k,i in enumerate(ix):
   for j in ix[k:]:
    if permits(i,j) and permits(j,i):sol.append((i,j))
 print('input',len(idx),'spectra',len(by),'permitted Gram pairs',len(sol))
 for i,j in sol[:40]:print(i,j,rr[i][1],rr[i][0],rr[j][0])
 (w/'pairtest.json').write_text(json.dumps(sol))
if __name__=='__main__':go(sys.argv[1],sys.argv[2]if len(sys.argv)>2 else 'r')
