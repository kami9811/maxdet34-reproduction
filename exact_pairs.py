"""Independent integer moment check on the four column-feasible Gram matrices."""
from collections import defaultdict
from itertools import product
from pathlib import Path
from exact_column_audit import quotient,roots
import json,sys

def multiply(A,B):
    cols=list(zip(*B));return [[sum(x*y for x,y in zip(r,c))for c in cols]for r in A]

def gram(row):
    s,d,A,B,Z=row
    g=[[17 if i==j else int((i<s)==(j<s))for j in range(34)]for i in range(34)]
    for off,ed in ((0,A),(s,B)):
        for i,j,z in ed:g[i+off][j+off]=g[j+off][i+off]=z
    for i,j,z in Z:g[i][j+s]=g[j+s][i]=z
    return g

def aggregates(row):
    s,d,A,B,Z=row;sz,q,c,_,_=quotient(s,A,B,Z);domain=[range(-m,m+1,2)for m in sz];domain[0]=[x for x in domain[0]if x>=0]
    out=[];v=len(sz)-1
    for u in product(*domain[:-1]):
        b=2*sum(q[v][i]*x for i,x in enumerate(u));a=c+sum(q[i][j]*x*y for i,x in enumerate(u)for j,y in enumerate(u))
        out.extend(u+(z,)for z in roots(q[v][v],b,a,domain[-1]))
    return out

def measures(row,depth):
    G=gram(row);s=row[0];u=aggregates(row)
    twins=lambda i,j:all(G[i][k]==G[j][k]for k in range(34)if k not in(i,j))
    groups=sorted({tuple(j for j in range(34)if twins(i,j))for i in range(34)},key=lambda g:(len(g),g))
    assert sum(map(len,groups))==34
    P=[[int(i==j)for j in range(34)]for i in range(34)]
    target=[[]for i in range(34)];avail={v:[]for v in u};trace=[]
    for _ in range(depth):
        P=multiply(P,G);T=multiply(P,G);trace.append(sum(P[i][i]for i in range(34)))
        for i in range(34):target[i].append(2*T[i][i])
        C=[[P[g[0]][h[0]]for h in groups]for g in groups];h=0
        for i,g in enumerate(groups):
            if len(g)>1:
                rest=P[g[0]][g[1]];h+=len(g)*(C[i][i]-rest);C[i][i]=rest
        for v in u:avail[v].append(h+sum(z*w*C[i][j]for i,z in enumerate(v)for j,w in enumerate(v)))
    return s,trace,target,{(tuple(p),(34-sum(v))//2%2)for v,p in avail.items()}

def run(path):
    rows=[json.loads(x)for x in (path/'grams.jsonl').read_text().splitlines()];idx=[i for i,tag,v in map(json.loads,(path/'outcomes.jsonl').read_text().splitlines())if tag=='survives'];assert len(idx)==4
    shape={i:measures(rows[i],4)for i in idx}
    for depth in range(5):
        def feasible(i,j):
            s,tr,T,_=shape[i];_,tr2,_,A=shape[j];allowed={(v[:depth],k)for v,k in A}
            return tr[:depth]==tr2[:depth] and any(all((tuple(t[:depth]),bool(r>=s)^c)in allowed for r,t in enumerate(T))for c in (False,True))
        pairs=[(i,j)for k,i in enumerate(idx)for j in idx[k:]if feasible(i,j)and feasible(j,i)]
        print('integer moments',depth,'Gram pairs',pairs)
    ref=json.loads((path/'pairtest.json').read_text());assert pairs==list(map(tuple,ref))
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else Path(__file__).parent/'reference')
