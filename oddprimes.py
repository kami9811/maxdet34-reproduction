"""Exact odd-prime restrictions and signed automorphism orders of explicit maximizers."""
from pathlib import Path
from math import prod
import subprocess
from sympy.combinatorics import Permutation,PermutationGroup
from sympy import factorint
from typeI_lift import matrix
root=Path(__file__).resolve().parent
def maxcycles(shape,p):
    return sum(s//p for s in shape)
def group(X):
    q='\n'.join(' '.join(map(str,r))for r in X)
    resp=subprocess.check_output([root/'build'/'automatrix'],input=q.encode()).decode()
    gen=[]
    for line in resp.splitlines():
        _,*nums=line.split();a=list(map(int,nums));gen.append(Permutation(a))
        for i in range(34):
          for j in range(34):
            x=a[i];y=a[68+j]-68
            assert X[i][j]==X[x%34][y%34]*(-1 if (x//34)^(y//34) else 1)
    G=PermutationGroup(gen);order=int(G.order());assert not order%2;return order//2
if __name__=='__main__':
 for sh in [[1,8,8,1,8,8],[16,2,8,8]]:
    a={p:[r for r in range(1,maxcycles(sh,p)+1)if r*(p+1)>=32]for p in [3,5,7,11,13,17,19,23,29,31]}
    print('shapes',sh,'odd prime cycle counts',{p:v for p,v in a.items()if v},flush=True)
 A=[[1]*34]+[[1]+[1-2*int(x)for x in line]for line in (root/'orrick33-binary.txt').read_text().splitlines()]
 B=[[1 if c=='+'else -1 for c in line]for line in (root/'witness34.txt').read_text().splitlines()]
 for name,X in [('Orrick',A),('Gaussian',B),('affine all positive',matrix(2)),('affine Hadamard',matrix(2,corner=((1,1),(1,-1))))]:
    o=group(X);print(name,'effective order',o,'factorization',factorint(o),flush=True)
