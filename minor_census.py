"""Classify the quotient action and bound inverse minors of every order-34 maximizer."""
from itertools import permutations,product,combinations
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
import json
from equality_quotients import BASE
from exact_column_audit import inverse
from typeI_lift import matrix

def acts(m,C):
    n=len(m)
    for p in permutations(range(n)):
        if any(m[i]!=m[j]for i,j in enumerate(p)):continue
        for g in product([-1,1],repeat=n):
            if all(C[p[i]][p[j]]==g[i]*g[j]*C[i][j] for i in range(n)for j in range(i)):
                yield p,g

def orbs(sol,G):
    # sol[h][g] is the sum of column h on row group g.
    def act(z,A,tr):
        p,t=A;k=len(p)
        if tr:return tuple(tuple(t[i]*z[j][p[i]]for i in range(k))for j in range(k))
        return tuple(tuple(t[i]*x for x in z[p[i]]) for i in range(k))
    todo={tuple(map(tuple,z)) for z in sol};out=[]
    while todo:
        seed=min(todo);orb={act(act(seed,a,0),b,1) for a in G for b in G}
        assert orb<=todo
        todo-=orb;out.append((seed,len(orb)))
    return out

def inv_terms(m,C,S):
    k=len(m);q=[[int(i==j)*16+m[j]*C[i][j] for j in range(k)] for i in range(k)]
    h=inverse(q)
    K=[[(h[i][j]-F(int(i==j),16))/m[j]for j in range(k)]for i in range(k)]
    assert all(K[i][j]==K[j][i] for i in range(k) for j in range(k))
    delta=[[sum(K[i][j]*S[g][j]for j in range(k))/2 for g in range(k)]for i in range(k)]
    return delta

def minor_stats(m,C,S):
    k=len(m);delta=inv_terms(m,C,S)
    signs={};hist=Counter()
    for i,j in product(range(k),repeat=2):
        nplus=(S[j][i]+m[i])//2
        signs[i,j]=[]
        for e,n in [(-1,m[i]-nplus),(1,nplus)]:
            if n:
                inv=delta[i][j]+F(e,32);hist[abs(inv)]+=n*m[j]
                signs[i,j].append(e)
    bound=F(0);opts=0
    # Repeated rows/columns here mean possibly equal types, never equal vertices.
    for i,x,j,y in product(range(k),repeat=4):
        if i==x and m[i]==1 or j==y and m[j]==1:continue
        for a,b,c,d in product(signs[i,j],signs[i,y],signs[x,j],signs[x,y]):
            if i==x and ((a==c and (m[i]+a*S[j][i])//2<2) or (b==d and (m[i]+b*S[y][i])//2<2)):continue
            if j==y and ((a==b and (m[j]+a*S[j][i]*m[j]//m[i])//2<2) or (c==d and (m[j]+c*S[j][x]*m[j]//m[x])//2<2)):continue
            z=abs((delta[i][j]+F(a,32))*(delta[x][y]+F(d,32))-(delta[i][y]+F(b,32))*(delta[x][j]+F(c,32)))
            if z>bound:bound=z;opts=0
            if z==bound:opts+=1
    return hist,bound,opts

def witness_minor(X):
    Q=inverse(X);den=2**20;A=[[int(x*den) for x in row]for row in Q]
    assert all(Q[i][j]*den==A[i][j]for i in range(34)for j in range(34))
    hist=Counter(abs(x)for row in A for x in row)
    mx=0;ct=0
    for i,j in combinations(range(34),2):
        a,b=A[i],A[j]
        for s,t in combinations(range(34),2):
            z=abs(a[s]*b[t]-a[t]*b[s])
            if z>mx:mx=z;ct=0
            if z==mx:ct+=1
    return {str(F(x,den)):c for x,c in sorted(hist.items())},F(mx,den*den),ct

def run():
    data=json.loads((BASE/'reference/equality_quotients.json').read_text())
    for typ,d in data.items():
        m=list(map(len,d['groups']));C=d['kernel'];G=list(acts(m,C));O=orbs(d['quotients'],G)
        print('type',typ,'quotient stabilizer',len(G),'quotient orbits',[u for z,u in O],flush=True)
        for S,n in O:
            h,v,c=minor_stats(m,C,S)
            gap=inv_terms(m,C,S);special={k for k,size in enumerate(m) if size<=2}
            for i,j in product(range(len(m)),repeat=2):
                for e in (-1,1):
                    if (m[i]+e*S[j][i])//2:
                        assert (gap[i][j]+F(e,32)==0)==(i in special and j in special)
            assert sum(m[i] for i in special)==2
            print('one-minor profile',dict(sorted(h.items())),'two-minor upper',v,'attaining sign/type combinations',c,flush=True)
    for corner in (((1,1),(1,1)),((1,1),(-1,-1)),((1,1),(1,-1))):
        X=matrix(2,corner)
        print('realized for corner',corner,witness_minor(X),flush=True)
if __name__=='__main__':run()

