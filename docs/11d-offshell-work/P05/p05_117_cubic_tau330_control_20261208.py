"""Two cubic Koszul blocks on the fixed comparison. Run with a compiled sparse rank reader."""
import subprocess, sys, tempfile
from collections import defaultdict
from p05_117_secondjet_deletion_20261208 import swap,base

def matrix(k,l,mu):
    M=base.basis(k,tuple(2*x-l for x in mu))
    rem=set(M); rows=defaultdict(dict); rd=[]; col=0
    orbits=[]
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
        orbits.append(orb)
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
    return rows,rd,orbits

def cycles():
    rows,rd,orbs=matrix(9,3,(1,1,1,1,0))
    E={}
    for j in rd:base.addrow(E,{j:1})
    for row in sorted(rows.values(),key=len):base.addrow(E,row)
    free=sorted(set(range(len(orbs)))-set(E))
    assert len(free)==9
    images=[]
    for z in free:
        v={z:1}
        for i in sorted(E,reverse=True):
            x=-sum(a*v.get(j,0) for j,a in E[i].items() if j!=i)%base.P
            if x:v[i]=x
        assert not set(rd).intersection(v)
        assert all(sum(v.get(j,0)*a for j,a in r.items())%base.P==0 for r in rows.values())
        w={}
        # Highest coefficient of tau(e1) has theta slot 16, up to a common nonzero scalar.
        for j,x in v.items():
            for m,s in orbs[j].items():
                if m&(1<<16):continue
                assert not m>>31
                sign=(-1)**((m&0xffff).bit_count())
                w[m|(1<<16)]=(x*s*sign)%base.P
        images.append(w)
    return images

def augmented(exe):
    W=cycles()
    rows,rd,orbs=matrix(11,3,(2,1,1,1,0))
    rds=set(rd); unread=[i for i in range(len(orbs)) if i not in rds]
    new={j:i for i,j in enumerate(unread)}
    columns=defaultdict(list)
    for h,w in enumerate(W):
        used=set()
        for j in rd:
            orb=orbs[j]; m=next(iter(orb))
            x=w.get(m^(1<<31),0)*orb[m]%base.P
            if x:columns[j].append((h,x))
            for m,s in orb.items():
                key=m^(1<<31)
                assert (s*x-w.get(key,0))%base.P==0
                if x:used.add(key)
        assert used==set(w)
    n=len(unread)
    with tempfile.TemporaryFile(mode='w+') as f:
        print(n+len(W),len(rows),len(W),file=f);print(*range(n,n+len(W)),file=f)
        for r in rows.values():
            v=defaultdict(int)
            for j,a in r.items():
                if j in new:v[new[j]]=a
                else:
                    for h,x in columns[j]:v[n+h]+=a*x
            v={j:y%base.P for j,y in v.items() if y%base.P}
            print(len(v),*(f'{j} {a}' for j,a in v.items()),file=f)
        f.flush();f.seek(0)
        aug,old,_=map(int,subprocess.check_output([exe],stdin=f,text=True).split())
    assert old==14681
    print('closed sources',len(W),'source products',list(map(len,W)),'unread rank',old,'augmented',aug,'gain',aug-old,flush=True)

if __name__=='__main__':augmented(sys.argv[1])
