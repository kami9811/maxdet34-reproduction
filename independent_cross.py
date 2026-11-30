"""Independent cross-block census of the real order-34 bound from diagonal representatives.

Use a single Cauchy estimate on the tensor support. Enumerate occupied rows
and columns first and populate each selected row by a nonempty signed word.
Evaluate full 34-by-34 integer determinants. Nothing is imported from the
original search or its quotient determinant implementation.
"""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations,product
import json
from math import isqrt
from pathlib import Path
from flint import fmpz_mat

BASE=Path(__file__).resolve().parent
GOAL=32**2*16**32

def block(n,ed):
    m=[[17 if i==j else 1 for j in range(n)]for i in range(n)]
    for i,j,v in ed:
        assert 0<=i<j<n and v%2 and abs(v)<=17
        m[i][j]=m[j][i]=v
    return m

def load_blocks(d,n):
    rows=[]
    for l in (d/f'b{n}.jsonl').read_text().splitlines():
        k,e=json.loads(l);e=tuple(map(tuple,e));m=block(n,e)
        assert int(fmpz_mat(m).det())==k
        rows.append((k,e,1+max((j for i,j,v in e),default=-1),max([1]+[abs(v)for i,j,v in e])))
    return sorted(rows,key=lambda el:-el[0])

def tensor_cap(ab,M):
    # In vec Z the number k of nonzeros is at most m=sum (Zij/2)^2.
    # On its support the Gram tensor has diagonal 289, off-diagonal <=17M.
    # Cauchy gives T=tr(C^-1 Z D^-1 Z^T) >= 4m/[289+17M(m-1)].
    # det(G) <= det(C)det(D) e^-T <= ab/(1+T).
    diff=ab-GOAL;alpha=17*M
    assert 4*GOAL>alpha*diff
    return diff*(289-alpha)//(4*GOAL-alpha*diff)

@lru_cache(maxsize=256)
def supports(core,size,budget):
    # Isolates beyond core are freely permutable. Every support has a
    # representative with its fresh vertices occupying the first free labels.
    out=[]
    for n in range(1,min(size,budget)+1):
        temp=[]
        for old in range(max(0,n+core-size),min(n,core)+1):
            for keys in combinations(range(core),old):
                temp.append(keys+tuple(range(core,core+n-old)))
        out.append(temp)
    return out

@lru_cache(maxsize=1024)
def row_words(columns,energy,first):
    out=[]
    for d in range(1,min(columns,energy)+1):
        for where in combinations(range(columns),d):
            for value in product(range(1,isqrt(energy-d+1)+1),repeat=d):
                cost=sum(a*a for a in value)
                if cost>energy:continue
                for signs in product((-1,1),repeat=d-int(first)):
                    sg=(1,)+signs if first else signs
                    out.append((cost,sum(1<<u for u in where),tuple((a,2*b*c)for a,b,c in zip(where,value,sg))))
    return out

def fill(nr,nc,cap):
    allbits=(1<<nc)-1
    def visit(i,left,used,z):
        if i==nr:
            if used==allbits:yield tuple(z)
            return
        for cost,mask,word in row_words(nc,left-(nr-i-1),i==0):
            used2=used|mask
            if (allbits^used2).bit_count()>left-cost:continue
            for j,v in word:z.append((i,j,v))
            yield from visit(i+1,left-cost,used2,z)
            del z[-len(word):]
    return visit(0,cap,0,[])

@lru_cache(maxsize=200)
def patterns(nr,nc,cap):return list(fill(nr,nc,cap))

def draw(entry,sgn):
    s,d,A,B,Z=entry
    E=tuple(map(tuple,Z));assert not E or E[0][2]>0
    return (s,d,tuple(map(tuple,A)),tuple(map(tuple,B)),E)

def run(s, directory):
    root=directory;t=34-s
    a=load_blocks(root,s);b=a if s==t else load_blocks(root,t)
    expected=Counter(draw(json.loads(l),1) for l in (root/'grams.jsonl').read_text().splitlines() if json.loads(l)[0]==s)
    obs=Counter();passes=Counter();cens=Counter()
    def record(d,A,B,Z):
        if d<GOAL:return
        y=isqrt(d)
        if y*y==d and y%65536==0:obs[(s,y//65536,A,B,Z)]+=1
    for i,(ad,A,corea,maxa) in enumerate(a):
        for j,(bd,B,coreb,maxb) in enumerate(b):
            prod0=ad*bd
            if prod0<GOAL:break
            if a is b and i>j:continue
            cap=tensor_cap(prod0,max(maxa,maxb));cens[cap]+=1
            record(prod0,A,B,());passes[0]+=1
            if not cap:continue
            C=block(s,A);D=block(t,B)
            M=fmpz_mat([r+[0]*t for r in C]+[[0]*s+r for r in D])
            for nr,R in enumerate(supports(corea,s,cap),1):
                for nc,S in enumerate(supports(coreb,t,cap),1):
                    pal=patterns(nr,nc,cap)
                    for rows in R:
                        for cols in S:
                            for word in pal:
                                Z=tuple((rows[u],cols[v],k)for u,v,k in word)
                                for u,v,k in Z:M[u,s+v]=M[s+v,u]=k
                                record(int(M.det()),A,B,Z);passes[len(Z)]+=1
                                for u,v,k in Z:M[u,s+v]=M[s+v,u]=0
    if obs!=expected:
        print('extra/missing sample:',list((obs-expected).items())[:2],list((expected-obs).items())[:2],flush=True)
        raise ValueError((sum(obs.values()),sum(expected.values())))
    result=dict(split=[s,t],blocks=[len(a),len(b)],budget_histogram=cens,arrangements_by_support=passes,match=sum(obs.values()))
    print(json.dumps(result),flush=True)
    return result
if __name__=='__main__':
    argument=argparse.ArgumentParser();argument.add_argument('sizes',nargs='*',type=int);argument.add_argument('--directory',type=Path,default=BASE/'runfull32')
    o=argument.parse_args()
    for s in o.sizes or range(9,18):run(s,o.directory)

