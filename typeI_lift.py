"""An eight-coordinate concrete Type-I near-EW plane lift and an exact word decomposition."""
from collections import Counter
from itertools import product
from math import prod
ID=list(product(range(4),range(2)))
WORD=(-1,-1,-1,-1,-1,1,-1,1)
def unit(x,y):return WORD[2*((x[0]-y[0])%4)+(x[1]^y[1])]
D=tuple(tuple(unit(x,y)for y in ID)for x in ID)
H=tuple(tuple((-1)**(bin(i&j).count('1')) for j in range(8))for i in range(8))
B=tuple(((-1)**i,(-1)**(i+j))for i,j in ID)
def mm(a,b):return [[sum(x*y for x,y in zip(r,c))for c in zip(*b)]for r in a]
def tr(m):return tuple(zip(*m))
def lifts():
    W=Counter();rest=[[x-y for x,y in zip(r,s)]for r,s in zip(D,H)]
    W[H]+=1
    def matrix(r,c,f=None):
        return tuple(tuple((1 if f is None else f(i,j))*H[r[i]][c[j]] for j in range(8))for i in range(8))
    def apply(v,z):
        W[v]+=z
        for i in range(8):
            for j in range(8):rest[i][j]-=z*v[i][j]
    # Permute copies of a 2-by-2 Walsh submatrix [[1,1],[1,-1]]
    # onto (i,7) x (j,7) and take a product of permutation differences.
    for i in range(7):
        for j in range(7):
            if rest[i][j]%4==0:continue
            rr=list(range(2,8));rr.insert(i,0);rr.append(1)
            cc=list(range(2,8));cc.insert(j,0);cc.append(1)
            a=rr[:];a[i],a[7]=a[7],a[i];b=cc[:];b[j],b[7]=b[7],b[j]
            for r,c,step in [(rr,cc,1),(a,cc,-1),(rr,b,-1),(a,b,1)]:apply(matrix(r,c),step)
    assert all(x%4==0 for row in rest for x in row)
    for i in range(8):
        for j in range(8):
            k=rest[i][j]//(4*H[i][j]);assert rest[i][j]==4*k*H[i][j]
            if not k:continue
            for si,sj,c in ((0,0,1),(1,0,-1),(0,1,-1),(1,1,1)):
                apply(matrix(range(8),range(8),lambda a,b:(-1)**((si*(a==i)+sj*(b==j))%2)),c*k)
    assert not any(x for row in rest for x in row)
    pos=Counter()
    for h,k in W.items():
        if k:pos[h if k>0 else tuple(tuple(-x for x in r)for r in h)]+=abs(k)
    def negative(h):return tuple(tuple(-x for x in r)for r in h)
    for h in list(pos):
        a=min(pos[h],pos[negative(h)]);pos[h]-=a;pos[negative(h)]-=a
    pos=+pos;assert all(sum(count*h[i][j]for h,count in pos.items())==D[i][j]for i in range(8) for j in range(8))
    return pos
def verify():
    a=mm(D,tr(D));b=mm(tr(D),D);assert a==b
    assert all(a[i][j]==8*(i==j)+2*(ID[i][1]==ID[j][1])-sum(x*y for x,y in zip(B[i],B[j]))for i in range(8)for j in range(8))
    assert mm(tr(B),B)==[[8,0],[0,8]] and not any(x for r in mm(D,B)+mm(tr(D),B)for x in r)
    L=lifts();eye=[[8*(i==j)for j in range(8)]for i in range(8)]
    assert all(mm(h,tr(h))==eye for h in L)
    m=sum(L.values());assert m%2==1
    print('Hadamards:',m,'distinct:',len(L),'core and both nullspaces verified')
    return m
def compact():
    import json
    from pathlib import Path
    V=json.loads(Path(__file__).with_name('typeI-seed-3.json').read_text())
    assert len(V)==3 and all(mm(h,tr(h))==[[8*(i==j)for j in range(8)]for i in range(8)]for h in V)
    assert all(sum(h[i][j]for h in V)==D[i][j]for i in range(8)for j in range(8))
    return V
def matrix(q,corner=((1,1),(1,1))):
    # Small positive controls, with binary polynomial representatives.
    pol={2:3,4:7,8:11}[q]
    def mul(a,b):
        s=0
        while b:
            if b&1:s^=a
            a<<=1;b>>=1
            if a>=q:a^=pol
        return s
    V=compact()
    for _ in range((q+1-len(V))//2):V.extend([H,tuple(tuple(-x for x in r) for r in H)])
    pairs=list(product(range(q),repeat=2));N=8*q*q;n=N+2
    def tile(x,y):
        if not x and not y:return D
        k=q if not x else next(k for k in range(q) if mul(x,k)==y)
        return V[k]
    X=[[tile(x^z,y^w)[i][j] for z,w in pairs for j in range(8)]+list(B[i]) for x,y in pairs for i in range(8)]
    X.extend([[B[j][i] for z,w in pairs for j in range(8)]+list(corner[i])for i in range(2)])
    return X
def direct(q):
    X=matrix(q);n=len(X)
    # Exact Bareiss on the actual sign matrix, without analytic compression.
    den=1;sign=1
    for i in range(n-1):
        if not X[i][i]:
            z=next(j for j in range(i+1,n)if X[j][i]);X[i],X[z]=X[z],X[i];sign=-sign
        row=X[i];p=row[i]
        for j in range(i+1,n):
            a=X[j];entry=a[i]
            for k in range(i+1,n):a[k]=(a[k]*p-entry*row[k])//den
        den=p
    det=abs(sign*X[-1][-1]);assert det==2*(n-2)**(n//2)
    print('direct sign-matrix determinant n=',n,'normalized by 2^(n-1):',det//(1<<(n-1)))
if __name__=='__main__':
    import sys
    verify();compact();print('three-summand certificate confirmed')
    for arg in sys.argv[1:]:direct(int(arg))


