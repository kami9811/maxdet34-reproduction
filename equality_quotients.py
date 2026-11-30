"""Simultaneous small quotient matrices for all record equality cases, in integers."""
from pathlib import Path
from itertools import product
from math import lcm
import json
from collections import Counter
BASE=Path(__file__).resolve().parent

def groups(s,A,B,Z):
    G=[[17 if i==j else int((i<s)==(j<s)) for j in range(34)]for i in range(34)]
    for off,ed in ((0,A),(s,B)):
        for i,j,v in ed:G[off+i][off+j]=G[off+j][off+i]=v
    for i,j,v in Z:G[i][s+j]=G[s+j][i]=v
    L=sorted({tuple(j for j in range(34)if all(G[i][k]==G[j][k] for k in range(34)if k not in (i,j))) for i in range(34)},key=lambda v:(len(v),v))
    C=[[G[V[0]][W[0]]-16*(i==j) for j,W in enumerate(L)] for i,V in enumerate(L)]
    assert all(G[i][j]==16*(i==j)+C[g][h]for g,V in enumerate(L)for h,W in enumerate(L)for i in V for j in W)
    return L,C

def det(A):
    if not A:return 1
    return sum((-1)**i*x*det([r[:i]+r[i+1:]for r in A[1:]])for i,x in enumerate(A[0]))

def quotients(L,C):
    m=list(map(len,L));D=lcm(*m);k=len(m);w=[D//d for d in m];out=[]
    assert det(C)
    def dot(a,b):return sum(x*y*z for x,y,z in zip(a,b,w))
    V=[]
    for n in m:
        sets=[[u for u in range(-g,g+1,2) if (n*u)%g==0 and ((n*u//g-n)%2)==0] for g in m]
        V.append([u for u in product(*sets) if dot(u,u)==2*D+32*(D//n)])
    def add(cap):
        h=len(cap)
        if h==k:
            A=list(zip(*cap))
            if all(sum(A[i][j]*A[l][j]*m[j] for j in range(k))==2*m[i]*m[l]*C[i][l]+32*m[i]*(i==l)for i in range(k)for l in range(i+1)):
                out.append(tuple(cap))
            return
        for u in V[h]:
            if all(dot(u,v)==2*D*C[h][j] for j,v in enumerate(cap)):
                add(cap+[u])
    add([])
    return m,V,out

def main():
    data=json.loads((BASE/'reference/summary.json').read_text())['winners'];combined={}
    for s,val,A,B,Z in data:
        L,C=groups(s,A,B,Z);m,V,sol=quotients(L,C)
        print('split',s,'classes',m,'Cdet',det(C),'valid columns',list(map(len,V)),'two-sided quotients',len(sol),flush=True)
        combined[str(s)]=dict(groups=L,kernel=C,quotients=sol)
    (BASE/'reference/equality_quotients.json').write_text(json.dumps(combined,separators=(',',':'))+'\n')
if __name__=='__main__':main()

