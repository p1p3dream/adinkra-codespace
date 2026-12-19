"""Signed transverse Weyl folding of the highest-coefficient Koszul differential."""
from collections import defaultdict
import p05_117_firstjet_165_deletion_20261208 as base


def swap(m,i):
    # Determinant-one adjacent swap of Fock axes, then exterior reorder.
    lo=1<<(3-i); hi=lo<<1
    out=0
    s=1
    while m:
        bit=m&-m
        b=bit.bit_length()-1
        m-=bit
        part=b&(hi|lo)
        t=b^(hi|lo) if part in (hi,lo) else b
        if part==lo:
            s=-s
        if (out>>(t+1)).bit_count()%2:
            s=-s
        out|=1<<t
    return out,s


def folded(k,l,mu):
    M=base.basis(k,tuple(2*x-l for x in mu))
    rem=set(M)
    gens=[i for i in range(4) if mu[i]==mu[i+1]]
    rows=defaultdict(dict); can_read=[]; cols=0
    for m in M:
        if m not in rem:continue
        orb={m:1}; q=[m]; dead=False
        while q:
            a=q.pop()
            for i in gens:
                b,s=swap(a,i); t=orb[a]*s
                if b in orb:
                    if orb[b]!=t:dead=True
                else:
                    orb[b]=t;q.append(b)
        assert all(a in rem for a in orb)
        rem.difference_update(orb)
        if dead:continue
        read=bool(m&(1<<31))
        z=defaultdict(int)
        for a,sg in orb.items():
            assert bool(a&(1<<31))==read
            for i in range(5):
                for b,v in base.action(a,i,l+1 if i==4 else 1).items():
                    z[i,b]+=sg*v
        for key,v in z.items():
            if v: rows[key][cols]=v
        if read:can_read.append(cols)
        cols+=1
    assert not rem
    E={}
    for r in sorted(rows.values(),key=len):base.addrow(E,r)
    rk=len(E)
    for j in can_read:base.addrow(E,{j:1})
    return [len(M),cols,rk,len(E),cols-rk,len(E)-rk]


if __name__=='__main__':
    expected = {
        ((1,1,1,1,0),9,3): [27246,1344,1326,1335,18,9],
        ((1,1,1,1,0),8,4): [2892,169,157,160,12,3],
        ((2,1,1,0,0),9,3): [16093,4282,4242,4259,40,17],
        ((2,1,1,0,0),8,4): [1562,435,414,418,21,4],
    }
    for (mu,k,l),want in expected.items():
        got=folded(k,l,mu)
        assert got==want,(mu,k,l,got)
        print(mu,k,l,got,flush=True)
