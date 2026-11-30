"""Fresh order-34 Gram traversal; use --simple for a structurally weaker prefix pruning control."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
import json,time
import blocks,gaussblocks,fastblocks,cross,factors,pairtest
from unique import unique
from classkeys import signature,full
from fullmoment import fullmoment
from exact_column_audit import main as audit
here=Path(__file__).resolve().parent

def read(path):return [json.loads(r) for r in path.read_text().splitlines()]

def run(simple,start,end,tag,combine):
    name=tag+('simple' if simple else 'full');w=here/(name+'32');w.mkdir(exist_ok=True)
    ref=json.loads((here/'reference'/'classkeys.json').read_text())
    mod=fastblocks if simple else gaussblocks;mod.bounds=fullmoment
    for s in range(start,end+1):
        tic=time.monotonic();path=w/f'raw{s}.jsonl';bp=w/f'b{s}.jsonl'
        if not path.exists():
            tmp=path.with_suffix('.partial');mod.generate(s,F(32),tmp);tmp.replace(path)
        rows=read(path);sig=signature(s,rows);assert sig==ref[str(s)],(s,sig,ref[str(s)])
        u=unique(s,rows);assert len(u)==sig[0]
        tmp=bp.with_suffix('.partial');tmp.write_text(''.join(json.dumps(r,separators=(',',':'))+'\n'for r in u));tmp.replace(bp)
        print('block certified',s,sig,'seconds',round(time.monotonic()-tic,2),flush=True)
    if not combine:return
    assert all((w/f'b{s}.jsonl').is_file() for s in range(9,26))
    tic=time.monotonic();cross.run(F(32),name);factors.run(F(32),50000000,name)
    rows=read(w/'grams.jsonl');sig=signature(34,[full(r)for r in rows]);assert sig==ref['full'],sig
    labels=read(w/'outcomes.jsonl');assert len(rows)==len(labels)
    for i,(j,tag,ray) in enumerate(labels):
        assert i==j and tag in ('survives','empty','sep')
        if tag=='survives':assert rows[j][1]==2**53
    audit(w,0);pairtest.go(F(32),name)
    ix={i for ij in json.loads((w/'pairtest.json').read_text())for i in ij}
    assert signature(34,[full(rows[i])for i in sorted(ix)])==ref['attained']
    from exact_pairs import run as exact_pairs
    exact_pairs(w)
    import controls
    print('unrestricted order-34 closure',Counter(k for i,k,v in labels),'signed classes',sig,'pair-test survivors',len(ix),'cross/column seconds',round(time.monotonic()-tic,2))
if __name__=='__main__':
    p=ArgumentParser();p.add_argument('--simple',action='store_true');p.add_argument('--from-size',type=int,default=9);p.add_argument('--to-size',type=int,default=25);p.add_argument('--prefix',default='run');p.add_argument('--blocks-only',action='store_true');a=p.parse_args()
    assert 9<=a.from_size<=26 and 8<=a.to_size<=25 and a.prefix.isalnum()
    run(a.simple,a.from_size,a.to_size,a.prefix,not a.blocks_only)
