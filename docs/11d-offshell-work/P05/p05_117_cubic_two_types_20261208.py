"""Two cubic Koszul blocks on the fixed comparison. Run with a compiled sparse rank reader."""
import subprocess, sys, tempfile
from collections import defaultdict
from p05_117_secondjet_deletion_20261208 import swap,base

def ranks(k,l,mu):
    M=base.basis(k,tuple(2*x-l for x in mu))
    rem=set(M); rows=defaultdict(dict); rd=[]; col=0
    gs=[i for i in range(4) if mu[i]==mu[i+1]]
    for m in M:
        if m not in rem:continue
        orb={m:1};q=[m];dead=False
        while q:
            a=q.pop()
            for g in gs:
                b,s=swap(a,g); sign=orb[a]*s
                if b not in orb:orb[b]=sign;q.append(b)
                elif orb[b]!=sign:dead=True
        assert all(a in rem for a in orb)
        rem.difference_update(orb)
        if dead:continue
        if m>>31:rd.append(col)
        z=defaultdict(int)
        for a,s in orb.items():
            assert a>>31==m>>31
            for i in range(5):
                for b,v in base.action(a,i,l+1 if i==4 else 1).items():z[i,b]+=s*v
        for j,v in z.items():
            if v:rows[j][col]=v
        col+=1
    assert not rem
    with tempfile.TemporaryFile(mode='w+') as f:
        print(col,len(rows),len(rd),file=f);print(*rd,file=f)
        for r in rows.values():
            print(len(r),*(f'{j} {v}' for j,v in r.items()),file=f)
        f.flush();f.seek(0)
        a,b,g=map(int,subprocess.check_output([sys.argv[1]],stdin=f,text=True).split())
    print(mu,k,l,len(M),col,len(rd),a,b,col-a,g,flush=True)

if __name__=='__main__':
    for mu in [(1,1,1,0,0),(2,1,1,1,0)]:
        for k,l in [(11,3),(10,4)]:ranks(k,l,mu)
