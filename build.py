"""Build the search and automorphism executables using the pinned nauty release."""
from hashlib import sha256
from pathlib import Path
import os,subprocess,tarfile
root=Path(__file__).resolve().parent
source=root/'vendor'/'nauty2_9_1.tar.gz';build=root/'build';build.mkdir(exist_ok=True)
assert sha256(source.read_bytes()).hexdigest()=='488fa906d10a372c72d2364c5dee48e0f7307004fbe52c2bce50c52de8cd873e'
nauty=build/'nauty2_9_1'
if not nauty.exists():
    with tarfile.open(source)as archive:archive.extractall(build,filter='data')
if not (nauty/'config.status').exists():subprocess.run(['sh','configure'],cwd=nauty,check=True)
subprocess.run(['make','-j2','labelg'],cwd=nauty,check=True)
cxx=os.environ.get('CXX','c++')
flags=['-std=c++17','-O3']
if os.environ.get('AUDIT_UBSAN')=='1':flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
for name in ('degrees','fast','fastdouble','blockcanon','automatrix'):
    command=[cxx,*flags,str(root/(name+'.cpp')),'-o',str(build/name)]
    if name in ('blockcanon','automatrix'):command+=['-I',str(nauty)]+[str(nauty/(u+'.o')) for u in ('nauty','nautil','naugraph','schreier','naurng')]
    subprocess.run(command,check=True)
