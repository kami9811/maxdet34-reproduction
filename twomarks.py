"""Exact one-edge determinant restoration without a weight-energy or Schur prefix cutoff."""
import json,sys,subprocess,hashlib
from pathlib import Path
from flint import fmpz_mat
here=Path(__file__).resolve().parent
package=here if (here/'reference/classkeys.json').is_file() else here/'repro'
def keys(s,rows):
    encoded=''.join(str(i)+''.join(' %d %d %d'%tuple(z) for z in ed)+'\n' for i,(d,ed) in enumerate(rows))
    return subprocess.check_output([package/'build/blockcanon',str(s),'keys'],input=encoded.encode()).splitlines()
def restore(s,root):
    base=[json.loads(x) for x in (root/f'simple{s}.jsonl').read_text().splitlines()]
    allrows=[];seen={};counts=[];rawcounts=[]
    goal=1024*16**(s-1)
    # Canonical labeling is used only after generation to form a comparison
    # signature. The actual expansion makes no use of the canonical key.
    level=[(d,ed,-1) for d,ed in base]
    while level:
        rawcounts.append(len(level))
        hashed=keys(s,[(v,ed) for v,ed,_ in level]);assert len(hashed)==len(level)
        nnew=0
        for ky,(v,ed,_) in zip(hashed,level):
            if ky in seen:assert seen[ky]==v
            else:seen[ky]=v;allrows.append((v,ed));nnew+=1
        counts.append(nnew);nextlevel=[]
        for d,ed,after in level:
            C=[[17 if i==j else 1 for j in range(s)]for i in range(s)]
            for i,j,w in ed:C[i][j]=C[j][i]=w
            M=fmpz_mat(C);assert int(M.det())==d
            nums,den=M.inv().numer_denom();den=int(den)
            adj=[[int(z) for z in row] for row in nums.tolist()]
            for i in range(s):
                for j in range(i):
                    ix=i*(i-1)//2+j
                    if ix<=after:continue
                    g=C[i][j]
                    assert abs(g)==1
                    h=adj[i][i]*adj[j][j]-adj[i][j]**2
                    assert h>0
                    for mag in range(3,18,2):
                        delta=(mag-1)*g
                        value=d*(den*den+2*delta*den*adj[i][j]-delta*delta*h)
                        if value*(50-s)<goal*den*den:break
                        assert value%(den*den)==0
                        new=[tuple(x) for x in ed if tuple(x[:2]) not in ((j,i),(i,j))]+[(j,i,g*mag)]
                        nextlevel.append((value//(den*den),sorted(new),ix))
        level=nextlevel
    h=hashlib.sha256()
    for k,d in sorted(seen.items()):h.update(k+b' '+str(d).encode()+b'\n')
    expected=json.loads((package/'reference/classkeys.json').read_text())[str(s)]
    print(s,'raw-simple',len(base),'labelled',rawcounts,'distinct by marked count',counts,'total',len(seen),'sha256',h.hexdigest(),'agreement',expected==[len(seen),h.hexdigest()],flush=True)
    assert expected==[len(seen),h.hexdigest()]
    (root/f'b{s}.jsonl').write_text(''.join(json.dumps(x,separators=(',',':'))+'\n' for x in allrows))
if __name__=='__main__':
    for s in range(int(sys.argv[1]),int(sys.argv[2])+1):restore(s,here/sys.argv[3])
