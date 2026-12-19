#!/usr/bin/env python3
"""Cost-bounded exact verification of the frozen 15-term witness."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from math import lcm
from pathlib import Path
from time import monotonic
import fcntl
import json
import sqlite3
import subprocess

import p05_full32_metric_d9_hook_after80 as J
import p05_full32_metric_d9_hook_read as H
import p05_full32_metric_d9_cubic_collocation as L
import p05_full32_metric_d9_hook_collocation as K

C,D,E,M,T,V,W,X,Z=H.C,H.D,H.E,H.M,H.T,H.V,H.W,H.X,H.Z
SEAL="e63d5fa2ef1b009d81f6c54a042b65de42ca7eac36f7431be635a6fc1c068b69"
AUDIT="2d88983a03a7f64499ac9b6e0e8890d55d8a7e090be94f3fdb6f24499319ed48"
PREFIX="p05_full32_metric_d9_hook_after80-20261203"
SKIP={58,84,93,117}
BATCH=12
SOURCE_CAP=5_000_000_000


def data():
    root,words,A,Y,x,ids,old,manifest,last=J.data()
    f=root/(PREFIX+".json");a=root/(PREFIX+"-audit.json")
    c=root/(PREFIX+"-candidate.json");s=root/(PREFIX+"-source.json")
    assert V.L.digest(f)==SEAL and V.L.digest(a)==AUDIT
    b=L.load(f)
    assert V.L.digest(c)==b["candidate_digest"] and V.L.digest(s)==b["source_digest"]
    C0=L.load(c);S0=L.load(s)
    assert C0["indices"]==[41,42,58,84,93,117] and S0==b["source"]
    for i,w,u,v in zip(C0["indices"],C0["words"],C0["complete_rows"],S0,strict=True):
        assert w==manifest[i]["word"] and v["manifest_index"]==i
        words.append(tuple(w));A.append(list(map(L.g,u)));Y.append(L.g(v["value"]))
    assert len(Y)==86 and len(x)==57 and [L.dot(q,x) for q in A]==Y
    assert b["panel_affine"]["exact_coefficients"]==L.stringify(x)
    touched=set(range(43))|SKIP
    assert len(touched)==47 and len(manifest)-len(touched)==744
    return root,words,A,Y,x,ids,old,manifest,last,touched


def quadratic_terms(components):
    """Split a Gaussian coefficient combination into real integer highest vectors."""
    out=[]
    for coord in range(2):
        T0={}
        dd=lcm(*(Q(s[coord]).denominator*d for e,d,s in components))
        for e,d,s in components:
            if not s[coord]:continue
            mu=Q(dd,d)*s[coord]
            assert mu.denominator==1
            for m,c in e.items():
                z=T0.get(m,0)+int(mu)*c
                if z:T0[m]=z
                elif m in T0:del T0[m]
        if T0:out.append((coord,T0,dd))
    return out


def vector_witness(reader,word,coeff):
    assert coeff[0]==coeff[2]==Z and coeff[1]!=Z
    q=W.mask(word)
    value=Z
    for j,s in ((16,W.ONE),(18,W.II)):
        assert not q&(1<<j)
        m=q|(1<<j)
        sign=(-1)**((q&((1<<j)-1)).bit_count())
        value=W.add(value,W.sm(sign,W.mul(s,reader.h(m,0))))
    return X.mul(coeff[1],value)


def packet_list(ps):
    old={};short=[];back=[]
    for p in ps:
        key=(p[1],tuple(sorted(p[2].items())))
        if key not in old:old[key]=len(short);short.append(p)
        back.append(old[key])
    return short,back


def canonical_digest(q):
    return sha256(json.dumps(q,separators=(",",":"),sort_keys=True).encode()).hexdigest()


class Engine:
    def __init__(self,root,work,x,ids,old,last,sealed):
        self.work=work
        self.executable=work/"project"
        if not self.executable.exists():
            cpp=Path(__file__).with_name("p05_full32_metric_d9_witness_projection.cpp")
            subprocess.run(["clang++","-O3","-std=c++17","-I/opt/homebrew/include",
                "-L/opt/homebrew/lib",cpp,"-lgmpxx","-lgmp","-o",self.executable],check=True)
        self.sql=sqlite3.connect(work/"projection.sqlite")
        self.sql.execute("CREATE TABLE IF NOT EXISTS r (k TEXT, m INTEGER, a TEXT, b TEXT, PRIMARY KEY(k,m))")
        self.groups=[]
        aci=[i for i in range(20) if x[i]!=Z]
        allc=L.load(root/(L.PREFIX+"-audit.json"))["cubic_copy_ids"]
        cwork=work/"cube-bind";cwork.mkdir(exist_ok=True)
        self.cub=L.Evaluator(root,cwork,[tuple(allc[i]) for i in aci])
        for h,members,high,(R,rd),tree in self.cub.groups:
            g={}
            for n,key in members:
                e,ed=high[n]
                g.setdefault(key[-1],[]).append((e,ed,x[aci[n]]))
            assert len(g)==1
            for j,parts in g.items():
                self.groups.append(("cubic",h,j,quadratic_terms(parts),R,rd,tree))
        self.hook=J.PanelHook(root,work,old,last,sealed)
        hparts={}
        for n,key in enumerate(ids):
            s=x[23+n]
            if s==Z:continue
            h=key[:5];i,j=key[-2:];nm="".join(map(str,h));tag=self.hook.meta[h]
            lf=self.hook.store/("left-cache" if tag["left_reused"] else "")/nm
            rf=self.hook.store/nm
            tree=self.hook.store/(nm+"-tree.json")
            assert V.L.digest(tree)==tag["tree"]
            e,ed=E.lift_left(self.hook.x,h,lf,tag["left"],i)
            if (h,j) not in hparts:
                R,rd,cons=H.right_exact(self.hook.x,h,rf,tag["right"],j)
                hparts[h,j]=[],R,rd,L.load(tree)
            hparts[h,j][0].append((e,ed,s))
        for (h,j),(l,R,rd,tree) in hparts.items():
            self.groups.append(("hook",h,j,quadratic_terms(l),R,rd,tree))
        self.right_work={}
        for family in ("cubic","hook"):
            p=work/("rhs-"+family);p.mkdir(exist_ok=True)
            self.right_work[family]=type("Storage",(),{"work":p,"x":self.frame(family)})()
        self.left_hash={}
        for family,h,j,parts,*_ in self.groups:
            for phase,e,ed in parts:
                self.left_hash[family,h,j,phase]=canonical_digest([ed,sorted(e.items())])
        self.gram=self.hook.gram
        X.solve=lambda G,R:L.Evaluator.gram_solve(self,G,R)
        self.right_roots={}
        for family in ("cubic","hook"):
            x=self.frame(family)
            arr=[]
            for rt in V.ROOTS:
                for r in X.gaussian_rows(x.M[-rt].T):
                    assert all(not b and abs(a)==1 for i,(a,b) in r)
                    arr.append(str(len(r))+" "+" ".join(f"{i} {a}" for i,(a,b) in r))
            self.right_roots[family]=arr

    def frame(self,family):
        return self.cub.x if family=="cubic" else self.hook.x

    def warm(self,base):
        # Only already certified exact right-Gram solves are imported. Their
        # tree, normalized right scale and literal packet key are checked on access.
        configs=[("cubic",base/"cubic/right-cache"),("hook",base/"right-cache")]
        for family,src in configs:
            dst=self.right_work[family].work/"right-cache"
            J.inherit_cache(src,dst)

    def apply(self,family,phase,e,ed,tree,rows,want,ctl):
        payload=[f"{len(tree)} {len(e)} {len(rows)+1} {len(want)+1}"]
        payload.extend(self.right_roots[family])
        payload.extend(f"{p} {r}" for _,p,r in tree)
        payload.extend(f"{m} {c}" for m,c in sorted(e.items()))
        for a in rows:
            payload.append(str(len(a)))
            payload.extend(f"{n} {b} {c}" for n,b,c in a)
        node,mask,expected=ctl
        payload.extend(["1",f"{node} 1 0"])
        payload.extend(f"{i} {m}" for i,m in want)
        payload.append(f"{len(rows)} {mask}")
        r=subprocess.run([self.executable],input="\n".join(payload)+"\n",text=True,capture_output=True,check=True)
        q=r.stdout.splitlines()
        if not q[0].startswith("ok "):
            if len(want)<2 or not q[0].startswith(("exact-dual-cache-cap","exact-dual-move-cap")):
                raise RuntimeError(q[0])
            j=len(want)//2
            a,u=self.apply(family,phase,e,ed,tree,rows,want[:j],ctl)
            b,v=self.apply(family,phase,e,ed,tree,rows,want[j:],ctl)
            return a+b,u+v
        result=[tuple(map(int,x.split())) for x in q[1:]]
        assert len(result)==len(want)+1 and result[-1]==(expected,0)
        return result[:-1],[q[0]]

    def exact_group(self,family,h,j,parts,R,rd,old,ps,short,back,out):
        H0=tuple(Q(v,2) for v in h);nm="".join(map(str,h))
        need={a[1] for a in short if M.weight(H0,a[1])}
        if not need:return []
        tree=old if old and need<={w for w,p,r in old} else V.F.FactoredPlan(
             self.cub.f if family=="cubic" else self.hook.f,H0,need).path
        tag=canonical_digest(tree)
        # The disk cache expects the same SHA of the tree as the archived
        # JSON line, rather than the compact digest used for the projection key.
        tg=sha256((json.dumps(tree)+"\n").encode()).hexdigest()
        nc=nm if family=="cubic" else nm+f"-right{j}"
        rem,rp=L.Evaluator.right_packet_cache(self.right_work[family],nc,tg,short,tree,R,rd)
        weights=defaultdict(list)
        for n,a in rem.items():
            for p,v in a.items():weights[p].append((n,v))
        den={};rows={}
        for p,a in weights.items():
            den[p]=lcm(*(Q(c).denominator for _,v in a for c in v))
            rows[p]=sorted((n,int(v[0]*den[p]),int(v[1]*den[p])) for n,v in a)
        masks=defaultdict(set)
        for packet,p in zip(ps,back,strict=True):
            if p in rows:masks[p].update(packet[3])
        use=sorted(masks);remap={p:n for n,p in enumerate(use)}
        chron=[]
        for phase,e,ed in parts:
            alpha={p:canonical_digest([family,h,j,tag,rd,self.left_hash[family,h,j,phase],rows[p]]) for p in use}
            values={};todo=[]
            with self.sql:
                for p in use:
                    seen={m:(int(a),int(b)) for m,a,b in self.sql.execute(
                        "SELECT m,a,b FROM r WHERE k=?",(alpha[p],)) if m in masks[p]}
                    for m,z in seen.items():values[p,m]=z
                    todo.extend((p,m) for m in sorted(masks[p]) if m not in seen)
                if todo:
                    a=next(t for t,(_,p,r) in enumerate(tree) if p==0)
                    E0=self.frame(family);ec={}
                    for m,c in e.items():
                        for k,(u,v) in X.ext(m,E0.E[-V.ROOTS[tree[a][2]]]).items():
                            assert not v
                            ec[k]=ec.get(k,0)+c*u
                    k=next(m for m in sorted(ec) if ec[m])
                    pairs,native=self.apply(family,phase,e,ed,tree,[rows[p] for p in use],
                                                 [(remap[p],m) for p,m in todo],(a,k,ec[k]))
                    assert len(pairs)==len(todo)
                    values.update(zip(todo,pairs,strict=True))
                    self.sql.executemany("INSERT OR IGNORE INTO r VALUES (?,?,?,?)",
                        ((alpha[p],m,str(a),str(b)) for (p,m),(a,b) in zip(todo,pairs,strict=True)))
                else:native=[]
            scale={p:Q(1024*rd,den[p]*ed*self.frame(family).pd) for p in use}
            if phase:scale={p:(0,a) for p,a in scale.items()}
            else:scale={p:(a,0) for p,a in scale.items()}
            for (idx,w,Q0,P0),p in zip(ps,back,strict=True):
                if p not in scale:continue
                ar=ai=0
                for m,(u,v) in P0.items():
                    a,b=values[p,m]
                    ar+=a*u-b*v;ai+=a*v+b*u
                out[idx]=W.add(out[idx],X.mul(scale[p],(ar,ai)))
            chron.append(dict(family=family,highest=h,right_copy=j,phase=phase,
                integer_high_scale=ed,shape_targets=len(need),right_covectors=len(use),
                unique_projected_masks=len(values),new_projected_masks=len(todo),native_runs=native,
                tree_sha256=tg,right=rp))
        return chron

    def read(self,words):
        out=[Z]*len(words);todo={};diag=[]
        for family in ("cubic","hook"):
            ps=self.frame(family).packets(words)
            todo[family]=(ps,*packet_list(ps))
        for family,h,j,parts,R,rd,tree in self.groups:
            diag.extend(self.exact_group(family,h,j,parts,R,rd,tree,*todo[family],out))
        return out,diag


def receipt_data(root,manifest,touched):
    remaining=[i for i in range(len(manifest)) if i not in touched]
    assert remaining[0]==43 and len(remaining)==744
    return remaining


def audit(work,output):
    root,words,A,Y,x,ids,old,manifest,last,touched=data()
    g=work/"receipt.json";p=L.load(g)
    assert p["parent"]==SEAL and p["parent_audit"]==AUDIT and p["manifest"]==L.MF
    todo=receipt_data(root,manifest,touched);done=[]
    matched=0;passing=0;failures=[];native_moves=0
    largest_move=largest_memo=source_work=native_runs=split_groups=0
    for e in p["batches"]:
        f=work/e["file"]
        assert V.L.digest(f)==e["sha256"]
        b=L.load(f)
        assert b["parent"]==SEAL
        assert b["indices"]==todo[len(done):len(done)+len(b["indices"])]
        assert b["source_work"]==e["source_work"]
        source_work+=b["source_work"]
        for d in b["candidate"]:
            split_groups+=int(len(d["native_runs"])>1)
            for native in d["native_runs"]:
                native_runs+=1
                tag,move,memo,hits,count=native.split()
                assert tag=="ok" and int(move)<=15_000_000 and int(memo)<=2_000_000
                largest_move=max(largest_move,int(move));largest_memo=max(largest_memo,int(memo))
                native_moves+=int(move)
        for r in b["rows"]:
            i=r["index"];assert i==todo[len(done)] and i not in touched
            assert r["word"]==manifest[i]["word"] and r["orbit_rows"]==manifest[i]["rows"]
            y=T.sumz(map(L.g,r["source_terms"]))
            assert y==L.g(r["source"])
            pred=W.add(L.g(r["projected_cubic_hook"]),L.g(r["vector"]))
            assert pred==L.g(r["prediction"])
            assert L.sub(y,pred)==L.g(r["residual"])
            if L.g(r["residual"])==Z:
                matched+=r["orbit_rows"]
                passing+=1
            else:failures.append(r)
            done.append(i)
    assert len(done)==p["actual_reads"] and matched==p["matched_literal_rows"]
    assert passing==p["matched_orbits"]
    assert failures==([p["mismatch"]] if p.get("mismatch") else [])
    assert p["first_unread"]==(todo[len(done)] if len(done)<len(todo) else None)
    assert p["untested_orbits"]==744-len(done)
    assert p["untested_literal_rows"]==sum(manifest[i]["rows"] for i in todo[len(done):])
    o=dict(schema="p05-d9-sparse-witness-stream-audit-v1",parent=V.L.digest(g),
           actual_reads=len(done),matched_literal_rows=matched,first_unread=p["first_unread"],
           untested_orbits=p["untested_orbits"],untested_literal_rows=p["untested_literal_rows"],
           total_source_cofactor_contributions=source_work,accepted_native_moves=native_moves,
           accepted_native_runs=native_runs,split_projection_groups=split_groups,
           largest_native_move_count=largest_move,largest_native_memo_entries=largest_memo,
           mismatch=p.get("mismatch"),blocker=p.get("blocker"))
    if len(touched|set(done))==len(manifest) and not failures:
        from math import comb
        oldside=L.load(root/"p05_full32_metric_d9_cubic_fit-20261203-audit.json")
        prior=oldside["fixed_a_v_M_free_Theta_present_certified"]
        absent=oldside["fixed_a_v_M_free_Theta_absent_structural"]
        present=prior+sum(r["rows"] for r in manifest)
        assert present==comb(15,5)*comb(14,3) and absent==comb(15,6)*comb(14,3)
        o["fixed_a_v_M_free_coverage"]=dict(theta_present=present,theta_absent_structural=absent,
                                           total=present+absent,manifest_orbits=len(manifest))
    output.write_text(json.dumps(o,indent=2)+"\n")
    print(json.dumps(o,indent=2))


def verification(work,output,sealed):
    # Replay all projected predictions without evaluating any source.
    # Require every projected mask to be present in the persisted exact cache.
    root,words,A,Y,x,ids,old,manifest,last,touched=data()
    parent=work/"receipt.json"
    r=L.load(parent)
    assert r["parent"]==SEAL
    engine=Engine(root,work,x,ids,old,last,sealed)
    checked=0
    for b in r["batches"]:
        f=work/b["file"];assert V.L.digest(f)==b["sha256"]
        batch=L.load(f)
        w=[tuple(manifest[i]["word"]) for i in batch["indices"]]
        y,diag=engine.read(w)
        assert not any(d["new_projected_masks"] for d in diag)
        head=y[:len(batch["rows"])]
        assert L.stringify(head)==[g["projected_cubic_hook"] for g in batch["rows"]]
        checked+=len(head)
    assert checked==r["actual_reads"]

    # Single literal native check of the combined left highest for each
    # factor, on the first newly read word, independent of the projected
    # mask evaluator. Reuse the exact right-Gram packets, not source paths.
    base=L.load(work/r["batches"][0]["file"])["rows"][0]
    w=[tuple(base["word"])]
    expected=L.g(base["projected_cubic_hook"])
    actual=Z;checks=[]
    q=work/"native-control";q.mkdir(exist_ok=True)
    for family,h,j,parts,R,rd,old in engine.groups:
        frame=engine.frame(family)
        ps=frame.packets(w);short,back=packet_list(ps)
        H0=tuple(Q(v,2) for v in h)
        wanted={p[1] for p in short if M.weight(H0,p[1])}
        if not wanted:continue
        tree=old if old and wanted<={w for w,p,r in old} else V.F.FactoredPlan(
            engine.cub.f if family=="cubic" else engine.hook.f,H0,wanted).path
        tg=sha256((json.dumps(tree)+"\n").encode()).hexdigest()
        nc="".join(map(str,h))+(f"-right{j}" if family=="hook" else "")
        raw,pr=L.Evaluator.right_packet_cache(engine.right_work[family],nc,tg,short,tree,R,rd)
        rhs={n:{i:v for i,k in enumerate(back) if k in a for v in [a[k]]} for n,a in raw.items()}
        for phase,e,ed in parts:
            val,tag=H.native_part(frame,ps,tree,e,ed,rhs,rd,
                  q/(family+"-"+"".join(map(str,h))+f"-{phase}"),engine.hook.exe,1)
            y=X.mul(val[0],(0,1) if phase else (1,0))
            actual=W.add(actual,y)
            checks.append(dict(family=family,highest=h,phase=phase,value=D.stringify(y),native=tag))
    assert actual==expected
    engine.sql.close()
    report=dict(schema="p05-d9-sparse-witness-projection-replay-v1",parent=V.L.digest(parent),
                all_projected_predictions_checked=checked,all_projected_masks_reused=True,
                native_control=dict(index=base["index"],word=base["word"],
                    native_sum=D.stringify(actual),packet_sum=D.stringify(expected),checks=checks),
                no_source_replay=True)
    output.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({k:v for k,v in report.items() if k!="native_control"},indent=2))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--max-batches",type=int,default=1000)
    p.add_argument("--audit",type=Path)
    p.add_argument("--verify-projections",type=Path)
    p.add_argument("--sealed-high",type=Path,default=Path("/tmp/p05-d9-hook-panel-unread-130001"))
    p.add_argument("--cache",type=Path,default=Path("/tmp/p05-d9-hook-after80-131134"))
    a=p.parse_args();q=a.work.resolve()
    if a.audit:
        audit(q,a.audit);return
    q.mkdir(exist_ok=True)
    lock=(q/"lock").open("w");fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    L.START=START;NSTART=__import__("p05_full32_metric_d9_hook_next_panel");NSTART.START=START
    if a.verify_projections:
        verification(q,a.verify_projections,a.sealed_high)
        return
    root,words,A,Y,x,ids,old,manifest,last,touched=data()
    todo=receipt_data(root,manifest,touched)
    f=q/"receipt.json"
    r=L.load(f) if f.exists() else dict(schema="p05-d9-sparse-witness-stream-v1",parent=SEAL,
        parent_audit=AUDIT,manifest=L.MF,coordinates=57,active_indices=[i for i,c in enumerate(x) if c!=Z],
        initial_live_orbits=len(todo),initial_live_literal_rows=sum(manifest[i]["rows"] for i in todo),
        previous_covered_indices=sorted(touched),batch_size=BATCH,source_work_cap=SOURCE_CAP,
        batches=[],actual_reads=0,matched_orbits=0,matched_literal_rows=0)
    assert r["parent"]==SEAL and len(r["active_indices"])==15
    if r.get("mismatch"):return
    r.pop("blocker",None)
    def save():
        remaining=todo[r["actual_reads"]:]
        r["first_unread"]=remaining[0] if remaining else None
        r["untested_orbits"]=len(remaining)
        r["untested_literal_rows"]=sum(manifest[i]["rows"] for i in remaining)
        C.save(f,r,START)
    save()
    engine=Engine(root,q,x,ids,old,last,a.sealed_high)
    engine.warm(a.cache)
    r["normalized_terms"]=[dict(family=i,highest=h,right_copy=j,real_imag_parts=[(p,d,len(e)) for p,e,d in b])
                           for i,h,j,b,*_ in engine.groups]
    reader=C.O.O.Reader()
    for _ in range(a.max_batches):
        offset=r["actual_reads"]
        if offset==len(todo) or r.get("mismatch"):break
        # Choose deterministic contiguous untested manifest entries and keep
        # per-request native caps; exact native subrequests bisect on a cap.
        ix=todo[offset:offset+BATCH]
        words=[tuple(manifest[i]["word"]) for i in ix]
        out=q/f"batch-{offset:04d}.json"
        try:
            combined,diag=engine.read(words)
        except (RuntimeError,AssertionError,subprocess.CalledProcessError) as e:
            r["blocker"]=dict(stage="literal candidate projection",index=ix[0],error=repr(e))
            save();break
        b=dict(schema="p05-d9-sparse-witness-batch-v1",parent=SEAL,indices=ix,rows=[],candidate=diag)
        work0=reader.work
        for i,w,pred0 in zip(ix,words,combined,strict=True):
            try:
                terms=[reader.read_sparse(z,w) for z in D.paths()]
                p1=vector_witness(reader,w,x[20:23])
            except (RuntimeError,AssertionError) as e:
                r["blocker"]=dict(stage="literal source/vector",index=i,work=reader.work,error=repr(e))
                break
            pred=W.add(pred0,p1)
            y=T.sumz(terms);e=L.sub(y,pred)
            b["rows"].append(dict(index=i,word=w,orbit_rows=manifest[i]["rows"],
                projected_cubic_hook=D.stringify(pred0),vector=D.stringify(p1),source_terms=L.stringify(terms),
                source=D.stringify(y),prediction=D.stringify(pred),residual=D.stringify(e)))
            if e!=Z:break
        if b["rows"]:
            b["source_work"]=reader.work-work0
            C.save(out,b,START)
            good=[z for z in b["rows"] if L.g(z["residual"])==Z]
            r["actual_reads"]+=len(b["rows"])
            r["matched_orbits"]+=len(good)
            r["matched_literal_rows"]+=sum(z["orbit_rows"] for z in good)
            r["batches"].append(dict(file=out.name,sha256=V.L.digest(out),
                first_manifest=b["rows"][0]["index"],last_manifest=b["rows"][-1]["index"],source_work=b["source_work"]))
            if len(good)<len(b["rows"]):r["mismatch"]=b["rows"][-1]
            save()
            print("reads",r["actual_reads"],"matched",r["matched_orbits"],"next",r["first_unread"],flush=True)
        if r.get("blocker") or r.get("mismatch"):break
    save()
    engine.sql.close()


if __name__=="__main__":
    START=monotonic()
    main()
