"""Fischer/Schur cross-edge budget and exact square determinant classification."""
from blocks import here,ub,mat,sets
from fractions import Fraction as F
from functools import cache
from itertools import product,combinations
from collections import Counter
from math import isqrt
from flint import fmpz_mat
import sys,json
def core(es):return 1+max((max(i,j)for i,j,v in es),default=-1)
def excess(s,E):
 v=[0]*s
 for i,j,w in E:v[i]+=abs(w)-1;v[j]+=abs(w)-1
 return max(v)
def cap(s,t,d,e,E,F,goal):
 a,b=excess(s,E),excess(t,F);m=((d*e-goal)*(16+s+a)*(16+t+b))//(4*goal)
 while m>0:
  k=((d*e-goal)*(16+min(s,m)+a)*(16+min(t,m)+b))//(4*goal)
  # On the actual cross-edge support, each row of D⊗C has diagonal 289.
  # Entries sharing one endpoint cost ≤17 plus 17 times its excess; all others ≤17 unless both maxima exceed this product.
  more=max(0,max([1]+[abs(z)for i,j,z in E])*max([1]+[abs(z)for i,j,z in F])-17)
  den=289+(17+more)*(m-1)+17*(a+b)
  h=((d*e-goal)*den)//(4*goal)
  k=min(k,h)
  if k>=m:break
  m=k
 # det(I-P)≤exp(-tr P). The Cauchy/Gershgorin bound can be tried at each m.
 while m:
  more=max(0,max([1]+[abs(z)for i,j,z in E])*max([1]+[abs(z)for i,j,z in F])-17)
  den=289+(17+more)*(m-1)+17*(a+b)
  if 2*(d*e-goal)*den**2>=goal*(8*m*den+16*m*m):break
  m-=1
 return m
@cache
def magnitudes(k,cap):
 return [v for v in product(range(1,isqrt(cap-k+1)+1),repeat=k) if sum(x*x for x in v)<=cap]
def cross(s,t,v,h,m):
 for k in range(m+1):
  if k==0:yield [];continue
  mult=magnitudes(k,m)
  for a in range(min(s-v,k)+1):
   for b in range(min(t-h,k)+1):
    for edges in combinations(product(range(v+a),range(h+b)),k):
     if len({x for x,y in edges if x>=v})!=a or len({y for x,y in edges if y>=h})!=b:continue
     for ma in mult:
      for tail in product((1,-1),repeat=k-1):
       yield [(i,j,2*z*p)for (i,j),z,p in zip(edges,ma,(1,)+tail)]
def det(s,t,A,B,Z):
 a=max(core(A),max((x+1 for x,y,w in Z),default=0));b=max(core(B),max((y+1 for x,y,w in Z),default=0))
 pa=[1]*a+([s-a]if s>a else []);pb=[1]*b+([t-b]if t>b else [])
 x=mat(len(pa),A);y=mat(len(pb),B);h=len(pa);j=len(pb)
 L=[row+[0]*j for row in x]+[[0]*h+row for row in y]
 for i,j,z in Z:L[i][h+j]=L[h+j][i]=z
 p=pa+pb
 for i,r in enumerate(L):
  for j,g in enumerate(p):
   L[i][j]=(r[j]-(16 if i==j else 0))*g+(16 if i==j else 0)
 return int(fmpz_mat(L).det())*16**(34-len(p))
def run(th,prefix='r'):
 work=here/(prefix+str(th).replace('/','-'));o=(work/'grams.jsonl').open('w');goal=(th*16**16)**2;ct=Counter();hi=Counter()
 for s in range(9,18):
  t=34-s
  if not(work/f'b{s}.jsonl').exists():continue
  aa=[json.loads(x)for x in(work/f'b{s}.jsonl').read_text().splitlines()]
  bb=[json.loads(x)for x in(work/f'b{t}.jsonl').read_text().splitlines()]
  aa.sort(key=lambda u:-u[0]);bb.sort(key=lambda u:-u[0])
  for i,(d,A)in enumerate(aa):
   for j,(e,B)in enumerate(bb):
    if d*e<goal:break
    if s==t and i>j:continue
    m=cap(s,t,d,e,A,B,goal);hi[s]=max(hi[s],m)
    for Z in cross(s,t,core(A),core(B),m):
     ct['tested']+=1
     v=det(s,t,A,B,Z) if Z else d*e
     if v<goal:continue
     y=isqrt(v)
     if y*y==v and y%65536==0:
      ct['positive']+=1;print(json.dumps([s,y//65536,A,B,Z],separators=(',',':')),file=o)
  print(s,'cap',hi[s],ct,flush=True)
 print('complete',ct,flush=True)
if __name__=='__main__':run(F(sys.argv[1]),sys.argv[2] if len(sys.argv)>2 else 'r')
