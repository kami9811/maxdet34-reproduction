"""Classify the diagonal parity blocks at a high threshold of real order 34."""
from functools import cache
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
from itertools import product,combinations
import subprocess,sys,json
from flint import fmpz_mat
here=Path(__file__).resolve().parent
def up(x):return -(-x.numerator//x.denominator)
def logbox(x):
 y=(x-1)/(x+1);lo=2*sum(y**(2*j+1)/(2*j+1)for j in range(28));return lo,lo+2*y**57/(57*(1-y*y))
def ub(s):return (16+s)*16**(s-1)
@cache
def bounds(s,th):
 t=34-s;rho=th**2/((16+s)*(16+t))
 if rho>1:return None
 _,h=logbox((16+s)/F(16));_,logloss=logbox(1/rho)
 c=s/F(16)+s/F(16+s)-2*h
 z=logloss*s**3/(12*c);tris=z.numerator//z.denominator
 m=0;scale=10**12
 while True:
  r=isqrt((s*(s-1)+16*(m+1))*scale**2//(s*(s-1)))
  if (17*scale+(s-1)*(r+1))*(17*scale-r)**(s-1)<rho*ub(s)*scale**s:break
  m+=1
 return tris,3*tris//s,m
def decode(z):
 n=z[0]-63;bits=[(x-63>>j)&1 for x in z[1:]for j in range(5,-1,-1)]
 return n,[(i,j)for (j,i),v in zip(((j,i)for j in range(1,n)for i in range(j)),bits)if v]
def mat(s,ed):
 a=[[int(i==j)*16+1 for j in range(s)]for i in range(s)]
 for i,j,z in ed:a[i][j]=a[j][i]=z
 return a
def bare(s,ed):
 # A group of isolates only contributes factor 16 and a one-column quotient.
 core=1+max((max(i,j)for i,j,z in ed),default=-1);rest=s-core;x=mat(core,ed)
 if rest:
  for row in x:row.append(rest)
  x.append([1]*core+[16+rest])
 return int(fmpz_mat(x).det())*16**max(0,rest-1)
def sets(v,k,n):
 if k==0:yield ();return
 for t in range(min(n-v,2*k)+1):
  needed=set(range(v,v+t))
  for f in combinations(combinations(range(v+t),2),k):
   if needed.issubset(j for e in f for j in e):yield f
def generate(s,th,out):
 rho=th**2/((16+s)*(50-s));T,edgecap,weightcap=bounds(s,th);root=here/'build'/'nauty2_9_1'
 num=0;mark=0
 for e in range(edgecap+1):
  if not e:gs=[b'?']
  else:
   proc=subprocess.Popen([here/'build'/'degrees',str(e),str(max(0,s*e-T)),'1',str((s-1)//2)],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
   canon=subprocess.Popen([root/'labelg','-q'],stdin=proc.stdout,stdout=subprocess.PIPE);proc.stdout.close()
   gs={z.strip()for z in canon.stdout if z[0]-63<=s}
   assert canon.wait()==0 and proc.wait()==0
  for z in gs:
   v,es=decode(z);adj=[set()for i in range(s)]
   for i,j in es:adj[i].add(j);adj[j].add(i)
   nt=sum(len(adj[i]&adj[j])for i,j in es)//3
   if s*e-sum(len(a)**2 for a in adj)+4*nt>T:continue
   if any(2*(len(adj[i])+len(adj[j])-2*(j in adj[i]))>2*(s-2)for i,j in combinations(range(s),2)):continue
   ed=[(i,j,-1)for i,j in es];base=bare(s,ed)
   if base<rho*ub(s):continue
   num+=1
   for k in range(weightcap+1):
    for marks in sets(v,k,s):
     for mags in product((3,5,7),repeat=k):
      if sum((a*a-1)//8 for a in mags)>weightcap:continue
      sign={(i,j):z for i,j,z in ed}
      for ij,a in zip(marks,mags):sign[ij]=a*sign.get(ij,1)
      edges=[(i,j,a)for (i,j),a in sorted(sign.items())];x=bare(s,edges)
      if x>=rho*ub(s):print(json.dumps([x,edges],separators=(',',':')),file=out);mark+=1
 print(s,'T,e,m',T,edgecap,weightcap,'simple',num,'marked',mark,flush=True)
if __name__=='__main__':
 th=F(sys.argv[1]);w=here/('r'+str(th).replace('/','-'));w.mkdir(exist_ok=True)
 for s in range(9,26):
  if bounds(s,th):
   with (w/f'b{s}.jsonl').open('w')as f:generate(s,th,f)
