#!/usr/bin/env python3
"""Disjoint stripped-orbit manifest and frozen D9 witness verification."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from time import monotonic
import gzip
import json
import subprocess
import numpy as np

import p05_full32_metric_c10_stripped_support as O
import p05_full32_metric_d9_cubic_promote as E

M,T,X,V,B,S,W,P=E.M,E.T,E.X,E.V,E.B,E.S,E.W,E.P
D=T.D
FIT="ebc662ca9de01488e619df5a5b553e3082981a8416a21ed2af31d038984692d4"
GAP=M.GAP
SIGNED="ae9e7522690299375b06142862215da944a472b6d4f106d329707af435732471"
Z=(0,0)
BATCH=12


def perms(r,file):
    from hashlib import sha256
    raw=gzip.decompress(file.read_bytes())
    assert sha256(raw).hexdigest()==SIGNED
    s=r.s.C;cp=np.argmax(abs(s),axis=0);cs=s[cp,range(32)]
    perm={};dg=set()
    lines=raw.decode().splitlines()
    assert len(lines)==5378
    for row in lines[2:]:
        a=list(map(int,row.split()))
        p=[0]*16+[16+a[j] for j in range(0,32,2)]
        s=[0]*16+[(-1)**a[j] for j in range(1,32,2)]
        for j in range(16,32):
            p[cp[j]]=int(cp[p[j]]);s[cp[j]]=int(s[j]*cs[p[j]]*cs[j])
        q=tuple(p);d=O.mask(i for i in range(32) if s[i]<0)
        perm.setdefault(q,d)
        if tuple(range(32))==q:dg.add(d)
    assert len(perm)==336 and len(dg)==16 and len(lines)-2==len(perm)*len(dg)
    return perm,O.gf_basis(sorted(dg))


def make_manifest(perm,db,old,new):
    rad=set(combinations(range(16),5))
    rad_groups=[]
    entries=[]
    forced=seeded=unseeded=already_new=0
    for R in sorted(rad):
        if R not in rad:continue
        orb={tuple(sorted(p[j] for j in R)) for p in perm}
        rad-=orb
        eligible=sorted(v for v in orb if 5 not in v)
        assert eligible
        rep=eligible[0]
        tr={}
        for p,d in perm.items():
            v,s=O.wt(rep,p,d)
            tr.setdefault(v,(p,d))
        assert set(tr)==orb
        st=[(p,d) for p,d in perm.items() if tuple(sorted(p[j] for j in rep))==rep]
        assert len(st)*len(tr)==len(perm)
        old_at={}
        for w,y in old.items():
            if w[:5] not in tr:continue
            p,d=tr[w[:5]]
            inv=O.gi(p)
            x=tuple(sorted(inv[j] for j in w));q,s=O.wt(x,p,d)
            assert q==w
            v=W.sm(s,y)
            if x in old_at:assert old_at[x]==v
            old_at[x]=v
        k=len(rad_groups)
        rad_groups.append(dict(radical=rep,eligible_radicals=eligible,all_radicals=len(orb),
             transports=[[w,*tr[w]] for w in eligible]))
        active=set(combinations(O.A,3))
        for a in sorted(active):
            if a not in active:continue
            w=rep+a
            b={};zero=any((O.mask(w)&d).bit_count()%2 for d in db)
            for p,d in st:
                v,s=O.wt(w,p,d)
                v=v[5:]
                if v in b and b[v]!=s:zero=True
                b.setdefault(v,s)
            assert b.keys()<=active
            active-=b.keys()
            seed=[W.sm(s,old_at[rep+x]) for x,s in b.items() if rep+x in old_at]
            assert not seed or all(v==seed[0] for v in seed)
            n=len(b)*len(eligible)
            if zero:
                assert all(v==Z for v in seed)
                forced+=n
                continue
            if seed:seeded+=n;continue
            if tuple(new["chosen_radical"]) in orb:
                already_new+=n
                continue
            entries.append(dict(word=w,radical_group=k,active_members=sorted(b.items()),rows=n))
            unseeded+=n
    assert not rad and len(rad_groups)==40
    assert (forced,seeded,already_new,unseeded,len(entries))==(956424,2220,2904,131544,791)
    entries.sort(key=lambda e:e["word"])
    # Independent disjoint enumeration of remaining literal row masks.
    seen=set()
    for o in entries:
        R=rad_groups[o["radical_group"]]["radical"]
        n=len(seen)
        for q,p,d in rad_groups[o["radical_group"]]["transports"]:
            for a,t in o["active_members"]:
                u,s=O.wt(R+a,p,d)
                assert tuple(u[:5])==q and 5 not in u and not {16,18}&set(u)
                d0=W.mask(u);assert d0 not in seen
                seen.add(d0)
        assert len(seen)-n==o["rows"]
    assert len(seen)==131544
    return dict(schema="p05-d9-remaining-orbit-manifest-v1",radical_groups=rad_groups,
       remaining=entries,rows=unseeded,orbits=len(entries),forced_zero=forced,
       inherited_seeded=seeded,previous_new_block_nonforced=already_new)


def preflight(r,entries):
    # A lower bound for the currently implemented shared subset reader,
    # assuming a perfect cache. Exclude auxiliary plain cofactors
    # requested by the product-rule terms, so this never overestimates.
    all8={W.mask(o["word"]) for o in entries}
    src=0
    prefix_counts=[]
    for k in range(8,0,-1):
        candidates={p[:k] for p in D.paths()}
        cc=0
        for t in candidates:
            a=t[-1]
            cc+=sum(sum(2*len(r.prepared(a,j,-1 if a in D.LINEAR else 16)[0])+
                                  (0 if a in D.LINEAR else 2*len(r.prepared(a,j,18)[0]))
                                  for j in W.word(w)) for w in all8)
        prefix_counts.append(dict(degree=k,words=len(all8),prefixes=len(candidates),contributions=cc))
        src+=cc
        if k>1:all8={u^(1<<j) for u in all8 for j in W.word(u)}
    g=[set() for i in range(16)]
    for o in entries:
        v=W.mask(o["word"])
        for a in (16,18):
            m=v|(1<<a)
            for k in r.K1:
                if k&m!=k:continue
                q=m^k
                for j in W.word(q):
                    if j>=16:
                        i=int(np.flatnonzero(r.Gk[:,j])[0])
                        g[i].add(q^(1<<j))
            for k in r.K2:
                if k&m!=k:continue
                q=m^k
                for j in range(16):
                    if not q&(1<<j):g[j].add(q|(1<<j))
    leaf=[]
    cand=0
    for k in range(6,0,-1):
        candidates={p[:k] for p in D.S.STEPS}
        n=sum(map(len,g))
        u=0
        for t in candidates:
            a=t[-1]
            for i,L in enumerate(g):
                if not L:continue
                c=[2*len(r.prepared(a,j,-1 if a in D.LINEAR else 16)[0])+
                          (0 if a in D.LINEAR else 2*(len(r.prepared(a,j,18)[0])+len(r.prepared(a,j,i)[0])))
                      for j in range(32)]
                # There are two separate physical source seeds in the
                # factored columns, sharing shape but not coefficients.
                u+=2*sum(sum(c[j] for j in W.word(w)) for w in L)
        cand+=u;leaf.append(dict(degree=k,directional_words=n,prefixes=len(candidates),contributions=u))
        if k>1:g=[{w^(1<<j) for w in L for j in W.word(w)} for L in g]
    return dict(source=src,factored=cand,total_lower_bound=src+cand,
                source_counts=prefix_counts,factored_counts=leaf,
                cap=5_000_000_000,batch_size=BATCH,
                scope="Even a perfect cache in this literal recurrence must do these contributions. Plain auxiliary cofactors excluded.")


def strip_row(r,w):
    a=tuple(sorted((*w,5)));s=-(-1)**a.index(5)
    return [W.sm(s,x) for x in r.read(a)]


class Cubics:
    def __init__(self,old,fit,work):
        self.old,self.fit,self.work=old,fit,work
        self.f=M.Frame();self.x=E.Frame(self.f)
        X.solve=E.E.solve
        h=(7,1,1,1,1);self.h=h
        src=json.loads((old/"receipt.json").read_text())
        assert V.L.digest(old/"receipt.json")==fit["parent"]
        q=next(q for q in src["blocks"] if tuple(q["weight_doubled"])==h)
        tree=old/"71111-tree.json";assert V.L.digest(tree)==q["tree_sha256"]
        self.trail=json.loads(tree.read_text())
        self.r,self.rd=E.lift_right(self.x,h,old/"71111",q["highest"][1],0)
        self.left=[E.lift_left(self.x,h,old/"71111",q["highest"][0],i) for i in (0,1)]
        self.exe=work/"exact"
        code=Path(__file__).with_name("p05_full32_metric_c10_dual_exact.cpp")
        subprocess.run(["clang++","-O3","-std=c++17","-I/opt/homebrew/include",
                 "-L/opt/homebrew/lib",code,"-lgmpxx","-lgmp","-o",self.exe],check=True)

    def read(self,words,b):
        ps=self.x.packets(words)
        have={w for w,p,r in self.trail}
        H=tuple(Q(q,2) for q in self.h)
        if any(w not in have and M.weight(H,w) for _,w,_,_ in ps):
            M.patch_weights()
            plan=V.F.FactoredPlan(self.f,H,{w for _,w,_,_ in ps})
            trail=plan.path
        else:
            trail=self.trail
        rhs,rp=X.r_read(self.x,self.r,ps,trail)
        cols=[];cert=[]
        for i,(e,ed) in enumerate(self.left):
            q,lc=E.native(self.x,ps,trail,e,ed,rhs,self.rd,len(words),str(self.exe),
                            self.work/f"batch-{b:03d}-71111-{i}.in")
            cols.append(q);cert.append(lc)
        return list(map(list,zip(*cols))),dict(right=rp,left=cert,weight_paths=len(trail))


def test(r,entry,cub,coef):
    w=tuple(entry["word"])
    C=strip_row(r,w)+cub
    source=T.sumz(r.read_sparse(p,w) for p in D.paths())
    pred=T.sumz(X.mul(a,b) for a,b in zip(coef,C,strict=True))
    return C,source,pred,W.add(source,W.neg(pred))


def quotient(fit,new,y,ep,oldy,oldC,C):
    key=[i for i in fit["membership"]["pivot_columns"]]
    # Determine pivots in the same saved column order on the full 39.
    a=X.membership([[q[i] for q in oldC] for i in key],oldy)
    assert a["source_in_span"] and a["rank"]==7
    piv=a["pivot_rows"]
    assert set(key)==set(range(1,8)) and all(q[0]==Z for q in oldC)
    if C[0]!=Z:
        # One-dimensional old freedom exists and can affect this row.
        # Do not fit it or infer inconsistency from the frozen residual.
        return dict(old_pivots=piv,old_kernel=[1,0,0,0,0,0,0,0],kernel_read=D.stringify(C[0]),
                    new_span_exclusion=False)
    coeff=X.membership([[oldC[j][i] for i in key] for j in piv],[C[i] for i in key])
    assert coeff["source_in_span"]
    b=list(map(S.D.gaussian,coeff["exact_combination_on_pivot_rows"]))
    assert all(T.sumz(X.mul(d,oldC[j][i]) for d,j in zip(b,piv))==C[i] for i in range(8))
    res=W.add(y,W.neg(T.sumz(X.mul(d,oldy[j]) for d,j in zip(b,piv))))
    assert res==ep and res!=Z
    return dict(old_pivots=piv,old_kernel=[1,0,0,0,0,0,0,0],kernel_read=["0","0"],
        subtract_coefficients=coeff["exact_combination_on_pivot_rows"],value=D.stringify(res),
        annihilates_all_eight=True,new_span_exclusion=True)


def main():
    ap=ArgumentParser(description=__doc__);ap.add_argument("old",type=Path);ap.add_argument("work",type=Path)
    z=ap.parse_args();t=monotonic();z.work.mkdir(exist_ok=False)
    d=D.S.D.R.DIR
    f=d/"p05_full32_metric_d9_cubic_fit-20261203.json"
    g=d/"p05_full32_metric_c10_stripped_support-20261203.json"
    assert V.L.digest(f)==FIT and V.L.digest(g)==GAP
    fit=json.loads(f.read_text());new=json.loads(g.read_text())
    coef=list(map(S.D.gaussian,fit["membership"]["exact_coefficients"]))
    words,y,C=M.data()
    for a in fit["columns"]:
        for row,c in zip(C,a["full"]):row.append(S.D.gaussian(c))
    assert len(words)==39 and len(coef)==8
    r=O.Reader()
    sg,db=perms(r,d/"p05_full32_metric_c10_stripped_support-20261203-stabilizer.txt.gz")
    manifest=make_manifest(sg,db,O.old_rows(),new["block"])
    mf=z.work/"manifest.json"
    mf.write_text(json.dumps(manifest,separators=(",",":"))+"\n")
    print("manifest",manifest["orbits"],manifest["rows"],flush=True,file=__import__("sys").stderr)
    p=preflight(r,manifest["remaining"])
    res=dict(schema="p05-d9-frozen-remaining-orbits-v1",fit=FIT,manifest=V.L.digest(mf),
             preflight=p,batches=[],matched_orbits=0,matched_rows=0)
    rec=z.work/"receipt.json"
    def save():
        res["seconds"]=monotonic()-t
        tmp=rec.with_suffix(".part");tmp.write_text(json.dumps(res,indent=2)+"\n");tmp.replace(rec)
    save()
    print("preflight",p["total_lower_bound"],flush=True,file=__import__("sys").stderr)
    cub=Cubics(z.old,fit,z.work)
    all=manifest["remaining"]
    for k in range(0,len(all),BATCH):
        b=all[k:k+BATCH]
        batch=dict(start=k,planned=len(b),covered=[],word_bound="actual native cap")
        res["batches"].append(batch)
        try:
            cols,proof=cub.read([tuple(c["word"]) for c in b],k//BATCH)
            batch["candidate_precompute"]=proof
            for j,(a,c) in enumerate(zip(b,cols)):
                R,Y,v,e=test(r,a,c,coef)
                row=dict(index=k+j,word=a["word"],orbit_rows=a["rows"],
                    source=D.stringify(Y),prediction=D.stringify(v),
                    full=[D.stringify(w) for w in R],residual=D.stringify(e))
                if e!=Z:
                    res["first_mismatch"]=row
                    res["quotient"]=quotient(fit,new,Y,e,y,C,R)
                    res["cofactor_ops"]=r.work
                    save();print(json.dumps(res["first_mismatch"],indent=2));return
                batch["covered"].append(row)
                res["matched_orbits"]+=1
                res["matched_rows"]+=a["rows"]
                save()
        except (RuntimeError,subprocess.CalledProcessError) as e:
            res["blocker"]=dict(before=k+len(batch["covered"]),error=str(e))
            save();return
    res["cofactor_ops"]=r.work;res["all_remaining_match"]=True;save()


if __name__=="__main__":
    main()
