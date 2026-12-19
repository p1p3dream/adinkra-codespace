#!/usr/bin/env python3
"""Restartable exact row collocation for the full pure-cubic D9 domain."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
import fcntl
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tarfile
from time import monotonic

import p05_full32_metric_d9_cubic_complete as C
import p05_full32_metric_d9_cubic_complete_exact as X0
import p05_full32_metric_d9_cubic_small_restart as Small

E,M,X,V,T,S,W,P = X0.E,C.M,C.X,C.V,C.T,C.S,C.W,C.P
D,Z = C.D,C.Z
PREFIX = "p05_full32_metric_d9_cubic_complete-20261203"
AUDIT = "457b42ec3f7bf29d5b7af5b2a914d0eed781921bd75149ccd39bee5a5af07942"
MF = "3b7706bfd4ba3af7b8f7986dcf2ce946ff515dd996e2f6299f7a57820bd3092c"
LIFT = [(0,Q(-3067,59310080)), (0,Q(-133101,830341120)),
        (0,Q(87765215,53806104576)), (0,Q(2667385,854065152)),
        (Q(-37543,1120960512),0), (Q(-2431565,16654270464),0),
        (Q(15617405,116579893248),0), (Q(-366215,5551423488),0)]
WIDTH, CEILING, BATCH = 20,12,6


def load(p):
    return json.loads(p.read_text())


def g(v):
    return S.D.gaussian(v)


def stringify(v):
    return list(map(D.stringify,v))


def dot(a,b):
    return T.sumz(X.mul(x,y) for x,y in zip(a,b,strict=True))


def sub(a,b):
    return W.add(a,W.neg(b))


def express(columns,target):
    if not columns:
        return []
    t=X.membership(columns,target)
    assert t["source_in_span"]
    return list(map(g,t["exact_combination_on_pivot_rows"]))


def thaw(rows,pc,row):
    """Eliminate by a nonsingular row-by-column pivot minor."""
    u=express([[r[j] for j in pc] for r in rows],[row[j] for j in pc])
    residual=[sub(v,dot(u,[r[j] for r in rows])) for j,v in enumerate(row)]
    return u,residual


def affine(rows,pc,values,lift):
    """Return a particular and every coefficient direction, including Koszul."""
    B=[[r[j] for r in rows] for j in pc]
    w=express(B,[sub(v,dot(r,lift)) for r,v in zip(rows,values,strict=True)])
    xi=lift.copy()
    for j,v in zip(pc,w,strict=True):xi[j]=W.add(xi[j],v)
    assert [dot(r,xi) for r in rows]==values
    ker=[]
    for j in range(WIDTH):
        if j in pc:continue
        v=[Z]*WIDTH;v[j]=(1,0)
        for k,a in zip(pc,express(B,[W.neg(r[j]) for r in rows]),strict=True):
            v[k]=a
        assert all(dot(r,v)==Z for r in rows)
        ker.append(stringify(v))
    return dict(particular=stringify(xi),kernel=ker,free_columns=WIDTH-len(pc),
                remaining_image_rank_ceiling=CEILING-len(pc))


def read_right(frame, high, packets, tree):
    """Reuse the exact transformed Gram row while visiting its paired columns."""
    transform=X.gg
    previous=None
    covector=None
    def share(x,v):
        nonlocal previous,covector
        if v is not previous:
            previous,covector=v,transform(x,v)
        return covector
    X.gg=share
    try:
        return X.r_read(frame,high,packets,tree)
    finally:
        X.gg=transform


class Evaluator:
    def __init__(self,root,work,ids):
        self.work,self.ids=work,ids
        self.f=M.Frame();self.x=E.Frame(self.f)
        self.exe=work/"dual-exact"
        code=Path(__file__).with_name("p05_full32_metric_c10_dual_exact.cpp")
        if not self.exe.exists():
            subprocess.run(["clang++","-O3","-std=c++17","-I/opt/homebrew/include",
                "-L/opt/homebrew/lib",code,"-lgmpxx","-lgmp","-o",self.exe],check=True)
        arc=root/(PREFIX+"-input.tgz")
        src=work/"archive"
        with tarfile.open(arc) as t:
            for m in t.getmembers():
                if m.name.endswith("/93111-0-0.in"):continue
                p=src/m.name
                if p.exists():continue
                assert m.isfile() and p.resolve().is_relative_to(src.resolve())
                p.parent.mkdir(exist_ok=True,parents=True)
                p.write_bytes(t.extractfile(m).read())
        rr=load(root/(PREFIX+"-reduced.json"))
        assert V.L.digest(src/"reduced/receipt.json")==V.L.digest(root/(PREFIX+"-reduced.json"))
        screen=load(src/"screen/receipt.json"); prior=load(src/"prior/receipt.json")
        assert V.L.digest(src/"screen/receipt.json")==V.L.digest(root/(PREFIX+"-screen.json"))
        assert V.L.digest(src/"prior/receipt.json")==C.SCREEN
        by=defaultdict(list)
        for n,key in enumerate(ids):by[key[:5]].append((n,key))
        self.groups=[]
        for h,members in by.items():
            nm="".join(map(str,h))
            if h==(3,3,1,1,1):
                er,ed,check=Small.left(self.f,self.x,src/"reduced",rr["left_highest"])
                assert json.loads(json.dumps(check))==rr["left_highest"]
                high={members[0][0]:(er,ed)}
                right=E.lift_right(self.x,h,src/"reduced"/nm,rr["right_highest"],0)
                self.groups.append((h,members,high,right,None))
                continue
            old=h in ((7,1,1,1,1),(3,3,3,3,3))
            scope=src/("prior" if old else "screen")
            sc=prior if old else screen
            meta=next(b for b in sc["blocks"] if tuple(b["weight_doubled" if old else "doubled_highest"])==h)
            assert all(k[-1]==0 for _,k in members)
            high={n:X0.left(self.x,k,scope/nm,meta["highest"][0])[:2] for n,k in members}
            right=E.lift_right(self.x,h,scope/nm,meta["highest"][1],0)
            p=scope/(nm+"-tree.json")
            assert V.L.digest(p)==meta["tree_sha256"]
            self.groups.append((h,members,high,right,load(p)))
        self.gram=work/"gram-exact"
        if not self.gram.exists():
            cc=Path(__file__).with_name("p05_full32_metric_d9_cubic_gram.cpp")
            subprocess.run(["clang++","-O3","-std=c++17","-I/opt/homebrew/include",
                "-L/opt/homebrew/lib",cc,"-lflint","-o",self.gram],check=True)
        X.solve=self.gram_solve
        M.patch_weights()

    def gram_solve(self,G,R):
        n,m=len(G),len(R[0])
        if not 8<=n<=1024 or m>1024 or any(v[1] for row in G for v in row):
            return E.E.solve(G,R)
        lines=[f"{n} {2*m}"]
        for a,b in zip(G,R,strict=True):
            line=[v[0] for v in a]+[v[0] for v in b]+[v[1] for v in b]
            lines.append(" ".join(map(str,line)))
        answer=subprocess.run([self.gram],input="\n".join(lines)+"\n",text=True,
                              capture_output=True,check=True)
        raw=[list(map(Q,line.split())) for line in answer.stdout.splitlines()]
        assert len(raw)==n and all(len(line)==2*m for line in raw)
        return [list(zip(row[:m],row[m:],strict=True)) for row in raw]

    def right_packet_cache(self,nm,tree_sha,short,tree,right,rd):
        # A cached column is keyed by the complete characteristic-zero
        # transported covector and by the normalized lowering tree.
        path=self.work/"right-cache"/f"{nm}-{tree_sha}.json"
        keys=[sha256(repr((t[1],sorted(t[2].items()))).encode()).hexdigest() for t in short]
        cache=load(path) if path.exists() else dict(tree=tree_sha,right_scale=rd,columns={})
        assert cache["tree"]==tree_sha and cache["right_scale"]==rd
        known=cache["columns"]
        ix=[j for j,k in enumerate(keys) if k not in known]
        rp={"exact_cache_hits":len(keys)-len(ix)}
        if ix:
            rr,m=read_right(self.x,right,[short[j] for j in ix],tree)
            prev={k:[] for k in ix}
            for n,row in rr.items():
                for j,v in row.items():prev[ix[j]].append((n,D.stringify(v)))
            for i in ix:known[keys[i]]=prev[i]
            rp.update(m)
            path.parent.mkdir(exist_ok=True)
            C.save(path,cache,START)
        full=defaultdict(dict)
        for j,k in enumerate(keys):
            for n,v in known[k]:
                full[n][j]=g(v)
        return full,rp

    def exterior(self,packets,tree,e,ed,rhs,rd,nrows,base,split=False):
        # Continue capped panels with disjoint child row packets; the right
        # solution and exact highest vector are unchanged.
        def walk(lo,hi,force=False):
            if not force:
                q=[]; back={}
                for i,(j,w,r,b) in enumerate(packets):
                    if lo<=j<hi:
                        back[i]=len(q);q.append((j-lo,w,r,b))
                D0={i:{back[j]:v for j,v in p.items() if j in back} for i,p in rhs.items()}
                D0={i:p for i,p in D0.items() if p}
                out=base.with_name(f"{base.name}-{lo}-{hi}.in")
                try:
                    v,record=E.native(self.x,q,tree,e,ed,D0,rd,hi-lo,str(self.exe),out)
                    return v,[dict(first=lo,last_exclusive=hi,**record)]
                except RuntimeError as err:
                    if hi-lo<2 or not str(err).startswith(("exact-dual-cache-cap","exact-dual-move-cap")):
                        raise
                    marker=base.with_name(f"{base.name}-{lo}-{hi}-cap.json")
                    marker.write_text(json.dumps(dict(error=str(err),input_sha=V.L.digest(out)))+"\n")
            n=(lo+hi)//2
            x,A=walk(lo,n);y,B=walk(n,hi)
            return x+y,A+B
        return walk(0,nrows,split)

    def read(self,indices,words):
        q=self.work/("batch-"+str(indices[0]).zfill(3));q.mkdir(exist_ok=True)
        packets=self.x.packets(words)
        # The right solve depends only on the transported covector, not
        # on row number or the transported exterior readout.
        lookup={};short=[]
        for p in packets:
            key=(p[1],tuple(sorted(p[2].items())))
            if key not in lookup:
                lookup[key]=len(short);short.append(p)
        # Fill the map without coupling packet multiplicity to the Gram.
        rev=[[] for p in short]
        for j,p in enumerate(packets):
            rev[lookup[(p[1],tuple(sorted(p[2].items())))]].append(j)
        desired={p[1] for p in short}
        result=[None]*len(self.ids); meta=[]
        for h,ids,high,(right,rd),old in self.groups:
            nm="".join(map(str,h))
            p=q/(nm+".json")
            if p.exists():
                a=load(p)
                assert a["indices"]==indices and a["words"]==list(map(list,words))
            else:
                H=tuple(Q(j,2) for j in h)
                need={w for w in desired if M.weight(H,w)}
                tree=old if old and need<={w for w,*_ in old} else (
                    V.F.FactoredPlan(self.f,H,need).path if need else [])
                a=dict(indices=indices,words=words,columns={},ids=[k for n,k in ids],
                       desired=len(need), packets=len(packets),unique_right_packets=len(short))
                if tree:
                    tree_file=q/(nm+"-tree.json")
                    tree_file.write_text(json.dumps(tree)+"\n")
                    a["tree_sha256"]=V.L.digest(tree_file)
                    compressed,rp=self.right_packet_cache(nm,a["tree_sha256"],short,tree,right,rd)
                    rhs={i:{j:v for k,v in row.items() for j in rev[k]} for i,row in compressed.items()}
                    a["right"]=rp
                    for n,k in ids:
                        e,ed=high[n]
                        v,lc=self.exterior(packets,tree,e,ed,rhs,rd,len(words),
                                q/(nm+f"-{k[-2]}-{k[-1]}"),split=(indices[0]==15 and nm=="73331"))
                        a["columns"][str(n)]=dict(full=stringify(v),exact_native=lc,
                                                  highest_scales=[ed,rd])
                else:
                    a["columns"]={str(n):dict(full=stringify([Z]*len(words)),weight_zero=True)
                                  for n,k in ids}
                C.save(p,a,START)
            for n,k in ids:
                result[n]=list(map(g,a["columns"][str(n)]["full"]))
            meta.append(dict(highest=h,sha256=V.L.digest(p),file=str(p.relative_to(self.work))))
        assert all(c is not None for c in result)
        return [list(v) for v in zip(*result,strict=True)],meta


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("--batches",type=int,default=1)
    args=parser.parse_args()
    assert 1<=args.batches<=8
    args.work=args.work.resolve();args.work.mkdir(exist_ok=True)
    lock=(args.work/"lock").open("w")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    root=D.S.D.R.DIR
    ap=root/(PREFIX+"-audit.json")
    assert V.L.digest(ap)==AUDIT
    A=load(ap);ids=list(map(tuple,A["cubic_copy_ids"]))
    assert len(ids)==len(set(ids))==WIDTH
    w,Y,_,_,_,_,_=C.data()
    frozen=[list(map(g,l)) for l in zip(*A["cubic_42_columns"],strict=True)]
    assert len(frozen)==42
    piv=A["projected_cubic"]["pivot_rows"]
    pc=A["projected_cubic"]["basis_columns"]
    assert len(piv)==len(pc)==8
    lift=[Z]*WIDTH
    for j,a in zip(pc,LIFT,strict=True):lift[j]=a
    assert [dot(r,lift) for r in frozen]==Y
    PIDs=[len(w)+j for j in range(3,791)]
    raw=gzip.decompress((root/"p05_full32_metric_d9_remaining_orbits-20261203-manifest.json.gz").read_bytes())
    assert sha256(raw).hexdigest()==MF
    manifest=json.loads(raw)["remaining"]
    assert len(manifest)==791 and sum(a["rows"] for a in manifest[3:])==131184
    assert [tuple(a["word"]) for a in manifest[:3]]==w[-3:]
    f=args.work/"receipt.json"
    if f.exists():
        out=load(f);assert out["audit"]==AUDIT and out["manifest"]==MF
        if out.get("dual"):return
    else:
        out=dict(schema="p05-d9-pure-cubic-image-driven-collocation-v1",
                 audit=AUDIT,manifest=MF,ids=ids,global_image_ceiling=CEILING,batch_limit=BATCH,
                 old_witness=stringify(lift),initial_pivot_rows=piv.copy(),initial_pivot_columns=pc.copy(),
                 next_manifest=3,rows=[],candidate_batches=[])
    # Reconstruct every cumulative constraint, never freeze the old particular.
    full={k:r for k,r in enumerate(frozen)}
    target=dict(enumerate(Y))
    for row in out["rows"]:
        i=row["row_id"];full[i]=list(map(g,row["candidate"]));target[i]=g(row["source"])
        if row["pivot_column"] is not None:
            pc.append(row["pivot_column"]);piv.append(i)
    reader=C.O.O.Reader()
    ev=Evaluator(root,args.work,ids)
    out.pop("blocker",None)

    def save():
        out["pivot_rows"]=piv
        out["pivot_columns"]=pc
        out["rank"]=len(pc)
        out["source_work_current_process"]=reader.work
        C.save(f,out,START)
    save()
    for _ in range(args.batches):
        a=out["next_manifest"]
        if a==len(manifest):break
        # Resume on a saved candidate panel even if it was partly source-checked.
        batch=next((b for b in out["candidate_batches"] if b["indices"][0]<=a<=b["indices"][-1]),None)
        if batch is None:
            ix=list(range(a,min(a+BATCH,len(manifest))))
            words=[tuple(manifest[i]["word"]) for i in ix]
            try:
                candidate,proof=ev.read(ix,words)
            except (RuntimeError, subprocess.CalledProcessError) as e:
                out["blocker"]=dict(stage="candidate",next_manifest=a,error=repr(e));save();return
            batch=dict(indices=ix,words=words,columns_read=WIDTH,metadata=proof,
                       candidate=[stringify(r) for r in candidate])
            out["candidate_batches"].append(batch);save()
        for i in batch["indices"]:
            if i<a:continue
            yrow=manifest[i];word=tuple(yrow["word"]);idx=len(w)+i
            c=list(map(g,batch["candidate"][batch["indices"].index(i)]))
            assert idx in PIDs
            b,res=thaw([full[j] for j in piv],pc,c)
            k=next((j for j,v in enumerate(res) if v!=Z),None)
            assert k is None or (k not in pc and len(pc)<CEILING)
            try:
                start=reader.work
                yy=T.sumz(reader.read_sparse(path,word) for path in D.paths())
            except (RuntimeError,AssertionError) as e:
                out["blocker"]=dict(stage="source",next_manifest=i,cofactor_work=reader.work,error=repr(e))
                save()
                return
            srcres=sub(yy,dot(b,[target[j] for j in piv]))
            out["rows"].append(dict(index=i,row_id=idx,word=word,orbit_rows=yrow["rows"],
                candidate=stringify(c),pivot_column=k,pivot_coefficient=D.stringify(res[k]) if k is not None else None,
                previous_pivots=piv.copy(),elimination=stringify(b),source=D.stringify(yy),
                source_residual=D.stringify(srcres),source_work=reader.work-start))
            full[idx]=c;target[idx]=yy
            out["next_manifest"]=i+1
            if k is None and srcres!=Z:
                dual=[(idx,(1,0))]+[(j,W.neg(v)) for j,v in zip(piv,b,strict=True) if v!=Z]
                assert all(dot([c for _,c in dual],[full[j][t] for j,_ in dual])==Z
                           for t in range(WIDTH))
                assert dot([c for _,c in dual],[target[j] for j,_ in dual])==srcres
                out["dual"]=dict(terms=[dict(row=j,value=D.stringify(c)) for j,c in dual],
                    source_value=D.stringify(srcres),kills_all_twenty=True,scope="pure symmetric-cubic D9 only")
                out["pre_obstruction_affine"]=affine([full[j] for j in piv],pc,[target[j] for j in piv],lift)
                save();return
            if k is not None:
                pc.append(k);piv.append(idx)
            save()
    out["compatible_affine"]=affine([full[j] for j in piv],pc,[target[j] for j in piv],lift)
    sol=list(map(g,out["compatible_affine"]["particular"]))
    assert all(dot(r,sol)==target[j] for j,r in full.items())
    save()


if __name__=="__main__":
    START=monotonic()
    main()
