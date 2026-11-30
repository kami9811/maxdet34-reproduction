"""Replay base search with Schur-prefix pruning and monotone absolute-correlation restoration."""
from blocks import *
from degreecut import taylormin
from gaussscore import table
def marks(s,es,cap,goal):
 v=1+max((max(i,j)for i,j,z in es),default=-1);keys={(tuple(sorted(es)),frozenset())};out={}
 for k in range(1,cap+1):
  nextset=set()
  for edge,marked in keys:
   existing={(i,j):z for i,j,z in edge};used=max([v]+[j+1 for i,j in existing]);energy=sum((existing[x]**2-1)//8 for x in marked)
   for ij, in sets(used,1,s):
    if ij in marked:continue
    orig=existing.get(ij,1)
    for m in (3,5,7,9):
     if energy+(m*m-1)//8>cap:break
     e1={**existing,ij:orig*m};es1=tuple(sorted((*ix,h)for ix,h in e1.items()))
     mr=marked|{ij};state=(es1,mr)
     if state in nextset:continue
     z=bare(s,es1)
     if z<goal:continue
     out[es1]=z;nextset.add(state)
  keys=nextset
  if not keys:break
 return out
def generate(s,th,path):
 t=34-s;rho=th*th/((16+s)*(16+t));T,edgecap,wcap=bounds(s,th);goal=rho*ub(s)
 threshold=(th*th*10**8/(16*(16+t)));threshold=threshold.numerator//threshold.denominator
 out={};total=0
 for e in range(edgecap+1):
  if not e:gg=[b'?']
  else:
   # Distinct degree cutoffs can depend on maximum degree. Include a range superset where contiguous cuts coincide.
   cutby={}
   for delta in range(1,min((s-1)//2,e)+1):
    cut=max(0,s*e-T,taylormin(s,e,th,delta))
    if cut<=2*e*delta:cutby.setdefault(cut,[]).append(delta)
   gg=set()
   scorefile=path.parent/f'score-{s}-{e}.txt'
   table(s,e,th,scorefile)
   for cut,ds in cutby.items():
    P=subprocess.Popen([here/'build'/'fastdouble',str(e),str(cut),str(min(ds)),str(max(ds)),str(s),str(threshold),str(T),str(scorefile)],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
    C=subprocess.Popen([here/'build'/'nauty2_9_1'/'labelg','-q'],stdin=P.stdout,stdout=subprocess.PIPE);P.stdout.close()
    gg.update(z.strip()for z in C.stdout);assert C.wait()==0 and P.wait()==0
  for z in gg:
   v,es=decode(z);adj=[set()for i in range(s)]
   for i,j in es:adj[i].add(j);adj[j].add(i)
   tri=sum(len(adj[i]&adj[j])for i,j in es)//3
   if s*e-sum(len(a)**2 for a in adj)+4*tri>T:continue
   if any(2*(len(adj[i])+len(adj[j])-2*(j in adj[i]))>2*(s-2)for i,j in combinations(range(s),2)):continue
   ed=tuple(sorted((i,j,-1)for i,j in es));d=bare(s,ed)
   if d<goal:continue
   total+=1;out[ed]=d;out.update(marks(s,ed,wcap,goal))
  print(s,e,'prefix-filter',len(gg),'simple',total,'marked',len(out),flush=True)
 with path.open('w')as f:
  for ed,d in out.items():print(json.dumps([d,ed],separators=(',',':')),file=f)
if __name__=='__main__':
 th=F(sys.argv[1]);w=here/(('gauss' if len(sys.argv)<=4 else sys.argv[4])+str(th).replace('/','-'));w.mkdir(exist_ok=True)
 lo,hi=map(int,sys.argv[2:4])if len(sys.argv)>2 else (9,25)
 for s in range(lo,hi+1):
  if bounds(s,th) and not (w/f'b{s}.jsonl').exists():generate(s,th,w/f'b{s}.jsonl')
