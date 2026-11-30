"""Independent exact rational Gram-column decision. No modular tests or LP solvers."""
from fractions import Fraction as F
from itertools import product
from math import isqrt,lcm,prod
from pathlib import Path
from collections import Counter
import argparse,json

def inverse(a):
    n=len(a);a=[[F(x) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(a)]
    for k in range(n):
        i=next(i for i in range(k,n) if a[i][k]);a[k],a[i]=a[i],a[k]
        x=a[k][k];a[k]=[z/x for z in a[k]]
        for i in range(n):
            if i!=k and (z:=a[i][k]):a[i]=[x-z*y for x,y in zip(a[i],a[k])]
    return [r[n:]for r in a]
def quotient(s,A,B,Z):
    g=[[17 if i==j else int((i<s)==(j<s)) for j in range(34)]for i in range(34)]
    for off,L in ((0,A),(s,B)):
        for i,j,z in L:g[i+off][j+off]=g[j+off][i+off]=z
    for i,j,z in Z:g[i][s+j]=g[s+j][i]=z
    # Two sites belong to the same group precisely when their transposition preserves the entire matrix.
    def twins(i,j):return all(k in (i,j)or g[i][k]==g[j][k] for k in range(34))
    cl=sorted({tuple(k for k in range(34)if twins(i,k))for i in range(34)},key=lambda c:(len(c),c))
    assert sum(map(len,cl))==34
    sizes=list(map(len,cl));n=len(cl);c=[g[v[0]][v[1]]if len(v)>1 else 0 for v in cl]
    Q=[[sum(g[v[0]][j] for j in w) for w in cl]for v in cl]
    h=inverse(Q);K=[[h[i][j]/sizes[j] for j in range(n)] for i in range(n)]
    # Perpendicular to the constant subspace of each twin class, G has eigenvalue 17-c_i.
    constant=F(-2)
    for i,m in enumerate(sizes):
        constant+=F(m,17-c[i]);K[i][i]-=F(1,m*(17-c[i]))
    assert all(K[i][j]==K[j][i] for i in range(n) for j in range(n))
    den=lcm(constant.denominator,*(x.denominator for row in K for x in row))
    C=int(constant*den);Q=[[int(x*den)for x in row]for row in K]
    coords=[(i,j)for i in range(n)for j in range(i+1)]
    target=[2*sum(g[u][w]for u in cl[i]for w in cl[j])for i,j in coords]
    return sizes,Q,C,coords,target
def roots(a,b,c,domain):
    if not a:
        if not b:return list(domain) if not c else []
        return [-c//b] if c%b==0 and -c//b in domain else []
    disc=b*b-4*a*c
    if disc<0:return []
    s=isqrt(disc)
    if s*s!=disc:return []
    return sorted({x//(2*a)for x in (-b+s,-b-s)if x%(2*a)==0 and x//(2*a) in domain})
def audit(row,label,slow=12000000):
    s,det,A,B,Z=row;sz,q,c,coords,t=quotient(s,A,B,Z);v=len(sz)
    domain=[range(-m,m+1,2)for m in sz]
    dom0=domain[0];domain[0]=[x for x in dom0 if x>=0]
    status,ray=label
    if slow and prod(map(len,domain[:-1]))>slow:return 'pending',0
    seen=0;amin=None
    def rec(i,p,y):
        nonlocal seen,amin
        if i==v-1:
            linear=2*sum(q[i][j]*a for j,a in enumerate(y))
            for x in roots(q[i][i],linear,p,domain[i]):
                seen+=1
                if status=='empty':raise ValueError('Feasible column found in purported empty case')
                if status=='sep':
                    z=y+[x];score=sum(w*(34*z[coords[k][0]]*z[coords[k][1]]-t[k])for k,w in ray)
                    assert score>0;amin=score if amin is None else min(amin,score)
            return
        mixed=2*sum(q[i][j]*a for j,a in enumerate(y))
        for x in domain[i]:rec(i+1,p+x*(mixed+x*q[i][i]),y+[x])
    rec(0,c,[])
    if status=='sep':assert seen and amin>0
    return status,seen
def main(path,limit):
    rows=[json.loads(l)for l in (path/'grams.jsonl').read_text().splitlines()]
    checks=[json.loads(l)for l in (path/'outcomes.jsonl').read_text().splitlines()];assert len(rows)==len(checks)
    counts=Counter()
    for j,((i,st,ray),row)in enumerate(zip(checks,rows)):
        assert i==j
        out,num=audit(row,(st,ray),limit);counts[out]+=1
        print(i,out,num,flush=True)
    print('rational column audit',dict(counts),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('path',type=Path);a.add_argument('--limit',type=int,default=12000000);s=a.parse_args();main(s.path,s.limit)
