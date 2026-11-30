"""Direct witnesses for each proposed order-34 equality Gram orbit on both axes."""
from pathlib import Path
import subprocess,json
from flint import fmpz_mat
from typeI_lift import matrix
from unique import unique
here=Path(__file__).resolve().parent
E17=[(i,8,-1)for i in range(8)]
E18=[(i,j,-1)for i in range(8)for j in (8,9)]
def positive(Q):
 n=34;F=fmpz_mat(Q);d=abs(int(F.det()));assert d==2**86
 answers=[]
 for X in (Q,list(zip(*Q))):
  parity=[sum(z==-1 for z in r)%2 for r in X]
  Ge=[[sum(u*v for u,v in zip(r,h))//2 for h in X]for r in X]
  groups=sorted(([i for i,p in enumerate(parity)if p==k]for k in (0,1)),key=len)
  assert all(Ge[i][j]==0 for i in groups[0]for j in groups[1])
  for g in groups:
   s=len(g);E=[(a,b,Ge[i][j])for a,i in enumerate(g)for b,j in enumerate(g)if a<b and Ge[i][j]!=1]
   ref={16:[],17:E17,18:E18}[s]
   assert len(unique(s,[(0,E),(0,ref)]))==1
  answers.append(tuple(map(len,groups)))
 return d,answers
q1=[[1]*34]+[[1]+[1-2*int(x)for x in line]for line in (here/'orrick33-binary.txt').read_text().splitlines()]
q2=[[1 if x=='+'else -1 for x in row]for row in (here/'witness34.txt').read_text().splitlines()]
for name,Q in [('Orrick',q1),('Gaussian realification',q2),('all-positive corner',matrix(2)),('Hadamard corner',matrix(2,corner=((1,1),(1,-1))))]:
 d,g=positive(Q);print(name,d,g)
