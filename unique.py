from pathlib import Path
import json,sys,subprocess
here=Path(__file__).resolve().parent
def unique(s,lines):
 lines=sorted(lines,key=lambda z:(len(z[1]),max((max(a,b)for a,b,w in z[1]),default=0),z[1]))
 inp=''.join(str(k)+''.join(' %d %d %d'%tuple(x)for x in es)+'\n'for k,(d,es)in enumerate(lines))
 ids=list(map(int,subprocess.check_output([here/'build'/'blockcanon',str(s)],input=inp.encode()).split()))
 return [lines[i]for i in ids]
if __name__=='__main__':
 for x in sys.argv[1:]:
  p=Path(x);s=int(p.stem[1:]);rows=list(map(json.loads,p.read_text().splitlines()));ls=unique(s,rows);print(s,len(rows),len(ls),flush=True)
