"""Whole degree-four second Tor on the archived regular graph, with exterior (not Clifford) signs."""
import array, hashlib, json, re, shlex, subprocess, sys, tempfile
from collections import defaultdict
from itertools import combinations
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'scripts/offshell11'))
import p05_full32_cartan_artinian_null_exhaustion as art

def weight(m,I):
    t=0
    for i,e in re.findall(r'x\((\d+)\)(?:\^(\d+))?',m):
        if int(e or 1)%2:t^=int(i)-1
    for i in I:t^=i
    return min(t,t^3)
def check(p,exe):
    T,B,M,qhash=art.quotient(p)
    groups={d:defaultdict(list) for d in (1,2,3)}
    for d in groups:
        for j,m in enumerate(B[d]):
            for I in combinations(range(16),4-d):groups[d][weight(m,I)].append((j,I))
    sums=[];blocks=[]
    for d in (1,2):
        total=0
        for key,src in sorted(groups[d].items()):
            tar={v:i for i,v in enumerate(groups[d+1][key])}
            buf=array.array('i',[len(tar),len(src),p])
            for col,(j,I) in enumerate(src):
                for r,i in enumerate(I):
                    J=I[:r]+I[r+1:]
                    for k,s in M[d,j,i].items():
                        buf.extend((tar[k,J],col,((-1)**r*s)%p))
            raw=buf.tobytes()
            rank=int(subprocess.check_output([exe],input=raw))
            blocks.append([d,key,len(src),len(tar),rank,hashlib.sha256(raw).hexdigest()]);total+=rank
        sums.append(total)
    return dict(prime=p,QS=qhash,ranks=sums,upper=8400-sum(sums),blocks=blocks)
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as temp:
        t=Path(temp);c=t/'rank.c';exe=t/'rank';c.write_text(art.C_RANK)
        flags=shlex.split(subprocess.check_output(['pkg-config','--cflags','--libs','flint'],text=True))
        subprocess.run(['cc','-O3',str(c),*flags,'-o',str(exe)],check=True)
        print(json.dumps([check(p,exe) for p in (32003,65521)],indent=2))
