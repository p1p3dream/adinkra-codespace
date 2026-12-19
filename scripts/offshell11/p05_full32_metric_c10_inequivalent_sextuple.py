#!/usr/bin/env python3
"""Signed little-group coverage and one inequivalent complete sextuple block."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from time import monotonic
import json
import subprocess
import numpy as np

import p05_full32_metric_c10_vector_dual_promote as E

N,J,X,V,B,S,P,W=E.N,E.J,E.X,E.V,E.B,E.S,E.P,E.W
K=J.K
D=K.SRC
FIT="ee59b310b87d7a9e126ccaf4741eb647f315eb9864df2e8318ffc6090c810072"
Z=(0,0)
ACT=tuple(i for i in range(16,32) if i not in (16,18))


def generators(src):
    G,C=src.s.G,src.s.C
    one=np.eye(32,dtype=np.int64)
    ans=[]
    ps=list(combinations(range(2,11),2))
    # Gamma2 Gamma_j generate the even transverse Clifford group.
    for j in range(3,11):
        ans.append((G[2]@G[j],("gamma",2,j)))
    for (i,j),(k,l) in combinations(ps,2):
        if len({i,j,k,l})!=4:continue
        U=(one+G[i]@G[j])@(one+G[k]@G[l])
        if np.all(np.sum(abs(U),axis=0)==2) and not (U%2).any():
            ans.append((U//2,("double",i,j,k,l)))
    assert len(ans)==50
    maps={}
    for U,nm in ans:
        p=np.argmax(abs(U),axis=0)
        s=U[p,range(32)]
        assert np.array_equal(U.T@U,one) and np.array_equal(U.T@C@U,C)
        assert np.array_equal(U@G[0],G[0]@U) and np.array_equal(U@G[1],G[1]@U)
        pm=[];sg=[]
        for a in range(11):
            M=U@G[a]@U.T
            m=[(i,u) for i in range(11) for u in (-1,1) if np.array_equal(M,u*G[i])]
            assert len(m)==1
            q,u=m[0];pm.append(q);sg.append(u)
        maps[tuple(map(int,p)),tuple(map(int,s))]=[nm,(),pm,sg]
    return ans,maps


def native_group(src,work):
    a,b=generators(src)
    data=str(len(a))+"\n"
    for U,n in a:
        p=np.argmax(abs(U),axis=0)
        s=U[p,range(32)]
        data+=" ".join(f"{j-16} {int(c<0)}" for j,c in zip(p[16:],s[16:]))+"\n"
    code=Path(__file__).with_name("p05_full32_metric_c10_signed_stabilizer.cpp")
    exe=work/"stab"
    subprocess.run(["clang++","-O3","-std=c++17",code,"-o",exe],check=True)
    r=subprocess.run([exe],input=data,text=True,capture_output=True,check=True)
    out=r.stdout.splitlines()
    group,moves,n=map(int,out[0].split())
    used=list(map(int,out[1].split()));assert len(used)==n
    # The whole generated group preserves C, so its active signed matrix
    # uniquely determines the radical half by commuting with C.
    C=src.s.C
    c=np.argmax(abs(C),axis=0)
    assert sorted(c[16:])==list(range(16)) and C[c[20],20]
    csg=C[c,range(32)]
    stab={}
    for row in out[2:]:
        x=list(map(int,row.split()));assert len(x)==32
        p=[0]*16+[16+x[j] for j in range(0,32,2)]
        s=[0]*16+[(-1)**x[j] for j in range(1,32,2)]
        for i in range(16,32):
            p[c[i]]=int(c[p[i]])
            s[c[i]]=int(s[i]*csg[p[i]]*csg[i])
        alpha=(s[16],0) if p[16]==16 else (0,s[18])
        assert p[20]==20 and p[5]==5 and {p[16],p[18]}=={16,18}
        im16=(s[16],0) if p[16]==16 else (0,s[18])
        im18=(s[16],0) if p[16]==18 else (0,s[18])
        assert im16==alpha and im18==W.mul(alpha,W.II)
        assert W.mul(W.mul(alpha,alpha),W.mul(alpha,alpha))==W.ONE
        stab[tuple(p),tuple(s)]=(alpha,s[20])
    # Only the actual generating matrices need intertwining checks.
    bases=set(a[i][1] for i in used)
    eq=K.mom_equivariance(src,{q:v for q,v in b.items() if v[0] in bases})
    return stab,dict(group_order=group,transitions=moves,generator_ids=used,
                       generators=[a[i][1] for i in used],
                       per_generator_momentum_nonzeros_checked=eq,
                       line_stabilizer_order=len(stab),group_output_hash=V.L.digest(
                           save_group(work,r.stdout)))


def save_group(w,s):
    p=w/"signed-stabilizer.txt"
    p.write_text(s)
    return p


def transport(w,p,s):
    z=tuple(p[i] for i in w)
    a=s[20]*K.prod(s[i] for i in w)*(-1)**sum(i>j for i,j in combinations(z,2))
    return tuple(sorted(z)),a


def coverage(G,prior):
    O={tuple(sorted(p[i] for i in K.RAD)) for p,s in G}
    triples=list(combinations(ACT,3))
    wc={w for o in O for w in (o+t for t in triples)}
    old=[len(wc)]
    assert len(wc)==len(O)*364
    for w in prior:
        wc.update(transport(w,p,s)[0] for p,s in G)
        old.append(len(wc))
    st=[(p,s) for p,s in G if tuple(sorted(p[i] for i in K.RAD))==K.RAD]
    pt=[(p,s) for p,s in st if all(p[i]==i for i in K.RAD)]
    ppt=[(p,s) for p,s in pt if all(s[i]==1 for i in K.RAD)]
    assert len(O)*len(st)==len(G)
    return wc,dict(sextuples=sorted(O),full_slice_rows=len(O)*364,with_old_rows=len(wc),
                   cumulative_distinct_rows=old,setwise_stabilizer=len(st),
                   pointwise_index_stabilizer=len(pt),pointwise_signed_stabilizer=len(ppt))


def orbit(G,R):
    H=[(p,s) for p,s in G if tuple(sorted(p[i] for i in R))==R]
    rem={R+q for q in combinations(ACT,3)}
    O=[]
    while rem:
        w=min(rem)
        orbit={};zero=False
        for p,s in H:
            y,d=transport(w,p,s)
            if y in orbit and d!=orbit[y]:zero=True
            orbit.setdefault(y,d)
        assert orbit.keys()<=rem
        rem-=orbit.keys()
        O.append((w,zero,sorted(orbit.items())))
    return O,H


def c_inputs(x,words,args,prior):
    d0,d1,d2=args
    aa=json.loads((d1/"receipt.json").read_text());bb=json.loads((d2/"receipt.json").read_text())
    cc=json.loads((d0/"receipt.json").read_text())
    assert V.L.digest(d0/"receipt.json")==K.MOD and V.L.digest(d1/"receipt.json")==N.PRIOR
    assert V.L.digest(d2/"receipt.json")==prior["restart"]
    records={}
    for d,block in ((d1,aa),(d2,bb)):
        for b in block["blocks"]:
            h=tuple(b["weight"])
            for e in b["evaluated"]:
                if "full" in e:records[(*h,*e["id"])]=(d,b,e)
    keys=[(2,2,2,2,2,0,0)]+[tuple(c["id"]) for c in prior["columns"]]
    ps=x.packets(words)
    wanted={w for _,w,_,_ in ps}
    oldtrees={}
    for key in keys:
        h,i,j=key[:5],key[5],key[6]
        nm="".join(map(str,h))
        if h==(2,)*5:
            root=d0/nm
            meta=[cc["blocks"][0][k] for k in ("E","R")]
            if j==0:t0=cc["first_nonzero"]["plan"]["selected_word_tree"]
            else:t0=records[key][1]["plan"]["selected_word_tree"]
            trail=[(B.ew(w),p,r) for w,p,r in t0]
        else:
            d,b,z=records[key]
            root=d/nm
            if h==(2,2,2,2,0):
                root=d1/nm;meta=aa["blocks"][-1]["highest"]
            else:meta=b["highest"]
            if d==d2:
                trail=json.loads((d2/(nm+f"-right-{j}.json")).read_text())["selected_tree"]
            else:
                trail=[(B.ew(w),p,r) for w,p,r in b["plan"]["selected_word_tree"]]
        have={w for w,p,r in trail}
        missing={w for w in wanted-have if B.weight_multiplicity(h,w)}
        if missing:
            plan=V.F.FactoredPlan(x.f,h,wanted)
            trail=plan.path
        yield key,root,meta,trail,len(missing),ps


def main():
    p=ArgumentParser(description=__doc__)
    for n in ("work","first","old","restart"):
        p.add_argument(n,type=Path)
    z=p.parse_args();start=monotonic()
    z.work.mkdir(exist_ok=False)
    f=D.S.D.R.DIR/"p05_full32_metric_c10_vector_dual_fit-20261203.json"
    assert V.L.digest(f)==FIT
    fit=json.loads(f.read_text())
    P0=[S.D.gaussian(c) for c in fit["membership"]["exact_combination_on_pivot_rows"]]
    pwords,Y,C,_,_,_,_=J.data()
    for c in fit["columns"]:
        for row,a in zip(C,c["full"],strict=True):row.append(S.D.gaussian(a))
    prior,_,_=S.inputs()
    src=K.Sparse();src.setup()
    G,metric=native_group(src,z.work)
    wc,cov=coverage(G,prior)
    # Preselect by representation-independent support alone. Prefer a
    # complete no-Theta(5) sextuple with a nonempty allowed sign sector.
    chosen=None;skipped=[]
    for R in combinations([i for i in range(16) if i!=5],6):
        orb,H=orbit(G,R)
        if any(w in wc for w,_,_ in orb):continue
        if all(q for w,q,k in orb):
            skipped.append(R);continue
        chosen=R;break
    assert chosen is not None
    allrad={tuple(sorted(p[i] for i in chosen)) for p,s in G}
    blockwords=[R+t for R in sorted(allrad) for t in combinations(ACT,3)]
    assert len(G)==len(allrad)*len(H) and not (wc&set(blockwords))
    reps=[w for w,no,_ in orb if not no]
    assert all(5 not in w for w in reps)
    res=dict(schema="p05-theta-nine-inequivalent-sextuple-v1",fit=FIT,
             group=metric,coverage=cov,chosen_sextuple=chosen,
             forced_zero_preselection_skips=skipped,sextuple_orbit=sorted(allrad),
             chosen_setwise_order=len(H),chosen_orbits=orb,reps=reps,read_columns=[])
    receipt=z.work/"receipt.json"
    def save():
        res["seconds"]=monotonic()-start
        receipt.write_text(json.dumps(res,indent=2)+"\n")
    save()
    print("orbit reps",len(reps),"sextuple orbit",len(allrad),flush=True,file=__import__("sys").stderr)
    exe=z.work/"exact"
    code=Path(__file__).with_name("p05_full32_metric_c10_dual_exact.cpp")
    subprocess.run(["clang++","-O3","-std=c++17","-I/opt/homebrew/include",
        "-L/opt/homebrew/lib",str(code),"-lgmpxx","-lgmp","-o",str(exe)],check=True)
    E.X.solve=E.solve
    f=V.Frame();x=X.Exact(f)
    A=D.primitives(src,"22");B0=D.primitives(src,"013")
    vals=[[A.get(W.mask(w),Z),B0.get(W.mask(w),Z),src.cheap(w,1),src.cheap(w,0)] for w in reps]
    rc={}
    for key,root,meta,trail,miss,ps in c_inputs(x,reps,(z.first,z.old,z.restart),fit):
        h,i,j=tuple(key[:5]),key[5],key[6]
        try:
            e,ed=E.lift_left(x,h,root,meta[0],i)
            if (*h,j) not in rc:
                r,rd=E.lift_right(x,h,root,meta[1],j)
                b,right=X.r_read(x,r,ps,trail)
                rc[(*h,j)]=(rd,b,right)
            rd,b,right=rc[(*h,j)]
            nm="".join(map(str,h))
            col,cert=E.native(x,ps,trail,e,ed,b,rd,len(reps),exe,z.work/f"{nm}-{i}-{j}.in")
        except (RuntimeError,subprocess.CalledProcessError) as err:
            res["blocker"]=dict(id=key,error=str(err));save();return
        for row,c in zip(vals,col):row.append(c)
        res["read_columns"].append(dict(id=key,exact=[D.stringify(c) for c in col],
                                      right=right,left=cert,missing_archived_weights=miss))
        save()
    by={w:c for w,c in zip(reps,vals)}
    valid={}
    for w,no,q in orb:
        val=[Z]*12 if no else by[w]
        for v,t in q:
            valid[v]=[W.sm(t,x) for x in val]
    check={}
    for p,s in G:
        O=tuple(sorted(p[i] for i in chosen))
        if O in check:continue
        check[O]=(p,s)
    assert len(check)==len(allrad)
    rows={}
    for p,s in check.values():
        for w,C0 in valid.items():
            k,t=transport(w,p,s)
            c=[W.sm(t,a) for a in C0]
            v=Z
            for a,b in zip(c,P0):v=W.add(v,X.mul(a,b))
            rows[k]=v
    assert set(rows)==set(blockwords)
    bad=[w for w in blockwords if rows[w]!=Z]
    res["tested_metrics"]=dict(base_rows=364,all_orbit_rows=len(blockwords),
         base_forced_zero=sum(len(q) for w,no,q in orb if no),
         mismatch_rows=len(bad),complete_coverage=len(rows))
    res["base_records"]=[dict(word=w,columns=[D.stringify(c) for c in a]) for w,a in zip(reps,vals)]
    if bad:
        w=bad[0]
        Rw=w[:6]
        p,s=check[Rw];inv=np.argsort(p)
        u=tuple(sorted(int(inv[i]) for i in w))
        w1,t=transport(u,p,s);assert w1==w
        c=[W.sm(t,a) for a in valid[u]]
        piv=fit["membership"]["pivot_rows"]
        q=X.membership([C[i] for i in piv],c)
        assert q["source_in_span"]
        co=list(map(S.D.gaussian,q["exact_combination_on_pivot_rows"]))
        t=Z
        for i,b in zip(piv,co):t=W.add(t,W.neg(X.mul(Y[i],b)))
        assert t==W.neg(rows[w])!=Z
        res["first_mismatch"]=dict(word=w,source=["0","0"],prediction=D.stringify(rows[w]),column_row=[D.stringify(v) for v in c],
            prior_pivot_rows=piv,subtract_coefficients=q["exact_combination_on_pivot_rows"],quotient_value=D.stringify(t))
    save()
    print(json.dumps(dict(coverage=cov,metrics=res["tested_metrics"],first_mismatch=res.get("first_mismatch")),indent=2))


if __name__=="__main__":
    main()
