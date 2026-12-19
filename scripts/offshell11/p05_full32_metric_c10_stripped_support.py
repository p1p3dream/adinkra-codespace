#!/usr/bin/env python3
"""Compress the stripped theta-five-present sector and test one complete new block."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
from time import monotonic
import json
import subprocess
import numpy as np

import p05_full32_metric_c10_theta_factor as T
import p05_full32_metric_c10_inequivalent_sextuple as I

X,V,B,S,W=T.X,T.V,I.B,T.S,T.W
D,K=T.D,I.K
A=I.ACT
Z=(0,0)
FIT="c2a668ea485ac1f03af3502e751e874dbaa225a567e027389b5dd0bdfb7e5bda"
SOURCE="64c8f1c2ffc329ef4bcf52690a9420a683655ca80f5fb51a2bf37d6e53f165b1"


def mask(q):
    return sum(1<<j for j in q)


def gf_basis(q):
    out={}
    for a in q:
        while a:
            j=a.bit_length()-1
            if j not in out:
                out[j]=a;break
            a^=out[j]
    return list(out.values())


def group(src,work):
    gg,cov=I.generators(src)
    data=f"{len(gg)}\n"
    for U,n in gg:
        p=np.argmax(abs(U),axis=0);s=U[p,range(32)]
        data+=" ".join(f"{j-16} {int(c<0)}" for j,c in zip(p[16:],s[16:]))+"\n"
    code=Path(__file__).with_name("p05_full32_metric_c10_signed_stabilizer.cpp")
    exe=work/"stab"
    subprocess.run(["clang++","-O3","-std=c++17",code,"-o",exe],check=True)
    r=subprocess.run([exe,"a-only"],input=data,text=True,capture_output=True,check=True)
    lines=r.stdout.splitlines()
    order,moves,n=map(int,lines[0].split());used=list(map(int,lines[1].split()))
    assert order==688128 and len(used)==n
    s=src.s.C;cp=np.argmax(abs(s),axis=0);cs=s[cp,range(32)]
    assert sorted(cp[16:])==list(range(16))
    perm={};diag=set();ph=Counter();hold_v=0
    for row in lines[2:]:
        q=list(map(int,row.split()));assert len(q)==32
        p=[0]*16+[16+q[j] for j in range(0,32,2)]
        s=[0]*16+[(-1)**q[j] for j in range(1,32,2)]
        for j in range(16,32):
            p[cp[j]]=int(cp[p[j]]);s[cp[j]]=int(s[j]*cs[p[j]]*cs[j])
        assert {p[16],p[18]}=={16,18}
        if p[16]==16:
            assert s[16]==s[18];phase=(s[16],0)
        else:
            assert s[16]==-s[18];phase=(0,s[18])
        assert W.mul(W.mul(phase,phase),W.mul(phase,phase))==W.ONE
        ph[str(phase)]+=1
        if p[20]==20:hold_v+=1
        q=tuple(p);d=mask(i for i in range(32) if s[i]<0)
        perm.setdefault(q,d)
        if tuple(range(32))==q:diag.add(d)
    assert hold_v==384 and len(lines)-2==len(perm)*len(diag)
    db=gf_basis(sorted(diag))
    assert len(diag)==2**len(db)
    # All signed lifts of a fixed permutation differ by this diagonal kernel.
    gens={gg[i][1] for i in used}
    eq=K.mom_equivariance(src,{q:v for q,v in cov.items() if v[0] in gens})
    f=I.save_group(work,r.stdout)
    return perm,db,dict(group_order=order,transitions=moves,a_line_stabilizer=len(lines)-2,
        restricted_a_v_check=hold_v,diagonal_order=len(diag),unsigned_order=len(perm),
        a_phases=ph,diag_basis=db,per_generator_momentum_nonzeros=eq,
        generators=[gg[i][1] for i in used],signed_group_rows_sha256=V.L.digest(f))


def gi(p):
    q=[0]*len(p)
    for i,j in enumerate(p):q[j]=i
    return tuple(q)


def wt(w,p,d):
    u=tuple(p[i] for i in w)
    ph=(-1)**((mask(w)&d).bit_count()+sum(a>b for a,b in combinations(u,2)))
    return tuple(sorted(u)),ph


def old_rows():
    d=D.S.D.R.DIR
    f=d/"p05_full32_metric_theta_nine_sextuple-20261203.json"
    assert V.L.digest(f)==SOURCE
    q=json.loads(f.read_text())
    old={tuple(r["word"]):S.D.gaussian(r["source"]) for r in q["records"]}
    w,y,_=S.inputs()
    for k,z in zip(w,y):
        assert k not in old or old[k]==z
        old[k]=z
    # Both stripped source and stripped image omit the common minus sign
    # and the same exterior insertion sign.
    return {tuple(j for j in q if j!=5):W.sm(-(-1)**q.index(5),z) for q,z in old.items()}


def compress(perm,db,old):
    allR=set(combinations(range(16),5))
    rec=[];known=0;forced=0;unchecked=0
    nf=0;old_forced=0;knownorbits=0;eligibleorbits=0
    chosen=None
    Rseen={w[:5] for w in old}
    covered=0
    for q in sorted(allR):
        if q not in allR:continue
        transport={}
        for p,d in perm.items():
            w,s=wt(q,p,d)
            transport.setdefault(w,(p,d,s))
        allR-=set(transport)
        eligible=[r for r in transport if 5 not in r]
        rep=min(eligible) if eligible else q
        if rep!=q:
            transport={}
            for p,d in perm.items():
                u,s=wt(rep,p,d)
                transport.setdefault(u,(p,d,s))
        setwise=[(p,d) for p,d in perm.items() if tuple(sorted(p[j] for j in rep))==rep]
        assert len(setwise)*len(transport)==len(perm)
        rad_equal=len(eligible)
        inv={r:(gi(p),d) for r,(p,d,s) in transport.items()}
        known_at={}
        touched=Rseen&set(transport)
        for u,z in old.items():
            R=u[:5]
            if R not in touched:continue
            p,d,phase=transport[R]
            x=tuple(sorted(inv[R][0][j] for j in u))
            assert x[:5]==rep
            w,s=wt(x,p,d)
            assert w==u
            if x in known_at:assert known_at[x]==W.sm(s,z)
            known_at[x]=W.sm(s,z)
        rem=set(combinations(A,3))
        bands=[]
        for t in sorted(rem):
            if t not in rem:continue
            w=rep+t;m=mask(w)
            mem={}
            zero=any((m&d).bit_count()%2 for d in db)
            for p,d in setwise:
                u,s=wt(w,p,d)
                u=u[5:]
                if u in mem and mem[u]!=s:zero=True
                mem.setdefault(u,s)
            assert mem.keys()<=rem
            rem-=mem.keys()
            seed=None
            for u,s in mem.items():
                if rep+u not in known_at:continue
                vals=W.sm(s,known_at[rep+u])
                if seed is not None:assert vals==seed
                seed=vals
            if not rad_equal:continue
            eligibleorbits+=1
            n=len(mem)*rad_equal
            covered+=n
            if zero:
                assert seed is None or seed==Z
                forced+=n;old_forced+=int(seed is not None)*n
            elif seed is not None:
                known+=n;knownorbits+=1
            else:unchecked+=n;nf+=1
            bands.append(dict(rep=t,zero=zero,seed=None if seed is None else D.stringify(seed),
                              members=sorted(mem.items())))
        uc=sum(not a["zero"] and a["seed"] is None for a in bands)
        kc=sum(a["seed"] is not None and not a["zero"] for a in bands)
        rec.append(dict(radical=rep,total_radical_orbit=len(transport),eligible_radical_orbit=rad_equal,
                        active_orbits=len(bands),unknown_nonforced_orbits=uc,
                        known_nonforced_orbits=kc,zero_orbits=sum(a["zero"] for a in bands)))
        if chosen is None and uc and not kc:
            # Lex first complete eligible block with at least one
            # unforced active orbit and no previously fitted nonforced orbit.
            chosen=(rep,eligible,transport,bands)
    assert covered==comb(15,5)*comb(14,3)==known+forced+unchecked
    count=dict(eligible_rows=covered,forced_zero_rows=forced,forced_zero_rows_also_seeded=old_forced,
        inherited_nonforced_matches=known,inherited_nonforced_orbits=knownorbits,
        unknown_nonforced_rows=unchecked,unknown_nonforced_orbits=nf,
        eligible_signed_orbits=eligibleorbits,radical_orbits_total=len(rec),
        eligible_radical_orbits=sum(r["eligible_radical_orbit"]>0 for r in rec))
    return rec,count,chosen


def sumz(q):
    r=Z
    for v in q:r=W.add(r,v)
    return r


def test(r,fit,chosen):
    R,eligible,tr,bands=chosen
    c=list(map(S.D.gaussian,fit["result"]["exact_coefficients"]))
    a=[];base={}
    for b in bands:
        t=b["rep"]
        w0=R+t
        if b["zero"]:
            Y=Z;col=[Z]*6
        else:
            w=tuple(sorted((*w0,5)));assert len(w)==9 and 5 not in w0
            ph=-(-1)**w.index(5)
            col=[W.sm(ph,z) for z in r.read(w)]
            Y=sumz(r.read_sparse(p,w0) for p in D.paths())
        pred=sumz(X.mul(x,y) for x,y in zip(c,col))
        for u,sg in b["members"]:
            base[R+u]=(W.sm(sg,Y),[W.sm(sg,z) for z in col],W.sm(sg,pred))
        a.append(dict(rep=w0,forced_zero=b["zero"],source=D.stringify(Y),
                      factored_columns=[D.stringify(x) for x in col],prediction=D.stringify(pred)))
    assert len(base)==364
    new={}
    for w in eligible:
        p,d,_=tr[w]
        for v,(y,C,x) in base.items():
            u,s=wt(v,p,d)
            new[u]=(W.sm(s,y),[W.sm(s,c) for c in C],W.sm(s,x))
    assert len(new)==364*len(eligible)
    bad=[u for u,(y,C,x) in sorted(new.items()) if y!=x]
    if bad:
        w=bad[0];y,C,x=new[w]
        w1=tuple(sorted((*w,5)));p=-(-1)**w1.index(5)
        cert=dict(stripped_word=w,original_word=w1,theta_insertion_prescription_sign=p,
                  stripped_source=D.stringify(y),stripped_prediction=D.stringify(x),
                  stripped_columns=[D.stringify(v) for v in C],
                  stripped_residual=D.stringify(W.add(y,W.neg(x))),
                  original_residual=D.stringify(W.sm(p,W.add(y,W.neg(x)))))
    else:cert=None
    return dict(chosen_radical=R,eligible_radical_orbit=sorted(eligible),
        total_radical_orbit=len(tr),active_orbits=len(bands),
        forced_active_orbits=sum(b["zero"] for b in bands),
        literal_representatives=sum(not b["zero"] for b in bands),
        complete_block_rows=len(new),mismatch_rows=len(bad),
        first_mismatch=cert,base_representative_reads=a,
        bands=bands)


class Reader(T.Reads):
    def read_sparse(self,p,w):
        a,b,_=self.eval(p,w)
        return W.sm(D.weight(p)[1],(int(a[0]),int(b[0])))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    z=p.parse_args();t=monotonic()
    z.work.mkdir(exist_ok=False)
    f=D.S.D.R.DIR/"p05_full32_metric_c10_theta_factor-20261203.json"
    assert V.L.digest(f)==FIT
    fit=json.loads(f.read_text())
    r=Reader()
    perm,db,grp=group(r,z.work)
    rad,cov,chosen=compress(perm,db,old_rows())
    saved=z.work/"receipt.json"
    out=dict(schema="p05-c10-stripped-support-v1",fit=FIT,group=grp,compression=cov,
             radical_orbit_inventory=rad)
    saved.write_text(json.dumps(out,indent=2)+"\n")
    print("compression",cov,flush=True,file=__import__("sys").stderr)
    assert chosen is not None
    out["block"]=test(r,fit,chosen)
    out["cofactor_ops"]=r.work;out["seconds"]=monotonic()-t
    saved.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(dict(compression=cov,block={k:v for k,v in out["block"].items()
        if k not in ("bands","base_representative_reads")}),indent=2))


if __name__=="__main__":
    main()
