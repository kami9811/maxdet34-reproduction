"""Fully independent signed-block traversal at the order-34 record threshold."""
from pathlib import Path
from argparse import ArgumentParser
import os,subprocess,sys
from two_moment_certificate import B,certify
from twomarks import restore
root=Path(__file__).resolve().parent
package=root if (root/'reference/classkeys.json').is_file() else root/'repro'
def go():
    p=ArgumentParser();p.add_argument('--out',type=Path,default=package/'two32')
    a=p.parse_args();dest=a.out.resolve();dest.mkdir(parents=True,exist_ok=True)
    binary=package/'build';nauty=binary/'nauty2_9_1'
    if not (binary/'blockcanon').is_file():subprocess.run([sys.executable,str(package/'build.py')],check=True)
    flags=['-O3','-std=c++17']
    if os.environ.get('AUDIT_UBSAN')=='1':flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
    for n,t in enumerate(B,9):
        x,y,g=certify(n,t+1)
        print('certified triangle maximum',n,t,'Hermite nodes',x,y,'strict margin >=',g,'*1e-9',flush=True)
    for name in ('twograph','twodet'):
        cmd=[os.environ.get('CXX','c++'),*flags,str(root/(name+'.cpp')),'-o',str(binary/name)]
        if name=='twograph':cmd+=['-I',str(nauty)]+[str(nauty/(v+'.o')) for v in ('nauty','nautil','naugraph','schreier','naurng')]
        subprocess.run(cmd,check=True)
    subprocess.run([binary/'twograph','9','25',dest,*map(str,B)],check=True)
    for n in range(9,26):
        subprocess.run([binary/'twodet',str(n),dest/f'k{n}.bin',dest/f'simple{n}.jsonl'],check=True)
        restore(n,dest)
if __name__=='__main__':go()
