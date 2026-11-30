"""Canonical signed-permutation keys independent of which minimum-switch representatives were retained."""
from hashlib import sha256
import json,subprocess
from blocks import here

def canonical(s,rows):
    text=''.join(str(k)+''.join(' %d %d %d'%tuple(x) for x in es)+'\n' for k,(d,es)in enumerate(rows))
    keys=subprocess.check_output([here/'build'/'blockcanon',str(s),'keys'],input=text.encode()).splitlines()
    assert len(keys)==len(rows)
    forms={}
    for key,(d,es)in zip(keys,rows):
        assert len(key)==s*(s-1)//2
        assert forms.setdefault(key,d)==d
    return forms

def signature(s,rows):
    keys=canonical(s,rows)
    h=sha256()
    for key,d in sorted(keys.items()):h.update(key+b' '+str(d).encode()+b'\n')
    return [len(keys),h.hexdigest()]

def full(row):
    s,d,A,B,Z=row;E=[tuple(e)for e in A]+[(s+i,s+j,w)for i,j,w in B]
    z={(i,j):w for i,j,w in Z}
    E.extend((i,s+j,z.get((i,j),0))for i in range(s)for j in range(34-s))
    return d,E
