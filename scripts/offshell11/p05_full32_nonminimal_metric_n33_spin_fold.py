#!/usr/bin/env python3
"""Literal signed Spin(9) coinvariant preflight for the sealed N33 B polynomial."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess

import numpy as np

import p05_full32_nonminimal_metric_n33_ind as D
import p05_full32_nonminimal_metric_n33_split_cost as S

P = D.P
MASK = bytes(i & 31 for i in range(256))
ONE = bytes(range(32))
B_HASH = "bdb29140a952855fc5d693e4d9721749bbae6302eb1e09425d6274e59a556a9b"
DIRECT_HASH = "69dad3f06c073900ee62dfbd1d6b4b961e577c9236b248fc5e3fbada7fbe0316"


def encode(m):
    perm = np.argmax(abs(m),axis=0)
    s = m[perm,np.arange(32)]
    assert (abs(s)==1).all() and (np.count_nonzero(m)==32)
    assert set(perm)==set(range(32))
    assert np.all((perm<16)==(np.arange(32)<16))
    return bytes(int(x)+32*int(y<0) for x,y in zip(perm,s))


def lifts(G,C):
    old = [G[2]@G[j] for j in range(3,11)]
    new = []
    axes = list(combinations(range(2,11),2))
    eye = np.eye(32,dtype=int)
    for (i,j),(k,l) in combinations(axes,2):
        if len({i,j,k,l})!=4:
            continue
        a,b = G[i]@G[j],G[k]@G[l]
        assert np.array_equal(a@a,-eye) and np.array_equal(b@b,-eye)
        twice = (eye+a)@(eye+b)
        if not (np.count_nonzero(twice)==32 and (abs(twice).max()==2)
                and (np.sum(abs(twice),axis=1)==2).all()):
            continue
        new.append(twice//2)
    assert len(new)==42
    for u in old+new:
        assert np.array_equal(u.T@u,eye) and np.array_equal(u.T@C@u,C)
        assert all(np.array_equal(u@G[a],G[a]@u) for a in (0,1))
    return [encode(m) for m in old+new]


def tables(g):
    return g + bytes(x^32 for x in g) + bytes(range(64,256))


def closure(gens):
    reps = {ONE:ONE}
    queue = [ONE]
    tabs = list(map(tables,gens))
    basis = {}
    for p in queue:
        x = reps[p]
        for tab in tabs:
            y = x.translate(tab)
            q = y.translate(MASK)
            if q not in reps:
                reps[q] = y
                queue.append(q)
            else:
                # Schreier loop: chosen(q)^(-1) * generator * chosen(p).
                m = sum((1<<i) for i,(a,b) in enumerate(zip(y,reps[q])) if a!=b)
                while m:
                    a = m.bit_length()
                    if a not in basis:
                        basis[a] = m
                        break
                    m ^= basis[a]
    assert len({p[:16] for p in reps})==len(reps)
    masks = sorted(basis.values())
    # Preserve the generated kernel under conjugation as an independent check.
    for g in gens:
        for m in masks:
            n = sum(1<<(g[i]&31) for i in range(32) if m>>i&1)
            for a in sorted(basis,reverse=True):
                if n>>(a-1)&1:
                    n ^= basis[a]
            assert n==0
    return list(reps.values()),masks


def move_key(k,g):
    seq = D.R.keys(k)
    out = tuple(g[x]&31 for x in seq)
    w = out[3:11]
    sign = (-1)**(sum(g[x]>>5 for x in seq)+sum(x>y for i,x in enumerate(w) for y in w[i+1:]))
    return D.I.pack((*sorted(out[:3]),*w,out[-1])),sign


def pair_table(G, gens):
    tab, cnt = D.V.build(G)
    rows = tab.splitlines()
    ng,nk = map(int,rows[0].split())
    start = 1+32*ng+nk
    end = start+2+sum(cnt)
    ax = []
    for n in cnt:
        assert int(rows[start])==n
        d = { (a,b,x,y):c
              for a,b,x,y,c in (map(int,r.split()) for r in rows[start+1:start+1+n])}
        assert len(d)==n==1024*9
        for g in gens:
            for (a,b,x,y),c in d.items():
                ro = (g[a]&31,g[b]&31,g[x]&31,g[y]&31)
                assert (d[ro]-(-1)**(sum(g[z]>>5 for z in (a,b,x,y)))*c)%P==0
        ax.append(d)
        start += n+1
    return sha256(("\n".join(rows[:end])+"\n").encode()).hexdigest(),ax


def fcontrol(C,gens,workdir):
    f = D.N.F
    out = []
    evaluate = f.evaluator()
    src = Path("/tmp/p05_n42_reversal_20261203/angular-N42.bin")
    digest = D.T.hfile(src)
    assert digest=="0669056179e4f4e3bcdc2eba189a0b29d9c50882a57d7b7208ee3d154545de4b"

    def literal(k, c=1):
        x = D.R.keys(k)
        q,_ = f.residual_read(C,{x:c})
        return evaluate(q)[0][1]

    # At least one nonzero control. Check all 42 new lifts on that same term.
    for i,(k,_) in enumerate(D.T.items(src)):
        if i==64:
            break
        f0 = literal(k)
        if f0:
            out.append((k,f0))
            break
    assert out,"No nonzero literal terminal control in the bounded panel"
    k,f0 = out[0]
    print(f"nonzero literal reference key {k}, value {f0}",file=__import__("sys").stderr,flush=True)
    for g in gens[8:]:
        a,s = move_key(k,g)
        assert literal(a,s)==f0, (k,a,s,f0)
    return {"key":k,"nonzero_literal_value":f0,"extra_generators_checked":len(gens)-8,
            "bound_control_bra_sha256":digest}


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--direct",required=True,type=Path)
    ap.add_argument("--save-table",type=Path)
    ap.add_argument("--save-fold",type=Path)
    opt=ap.parse_args()
    p=D.R.DIR/"p05_full32_nonminimal_metric_n33_ind-20261203.json"
    assert D.T.hfile(p)==DIRECT_HASH
    old=json.loads(p.read_text())
    base=opt.direct.resolve()
    bp=base/"poly-B.bin"
    assert D.T.hfile(bp)==B_HASH and not (base/"exclusive.lock").exists()
    assert all(not q or base not in q.resolve().parents for q in (opt.save_table,opt.save_fold))
    fol,fn="h_spinor_1760_physical_join_v1","device_report.json.basis.bin"
    a=D.A
    assert D.T.hfile(a.R/fol/fn)==a.BINDS[f"{fol}/{fn}"]
    G=a.load(fol,16392,(11,32,32),"i1",b"H1760MJ1",fn).astype(int)
    C=a.load(fol,16392+11264,(32,32),"i1",b"H1760MJ1",fn).astype(int)
    gens=lifts(G,C)
    ph,ax=pair_table(G,gens)
    assert ph==old["angular_table_sha256"]
    extra_reps,extra_kernel=closure(gens[8:])
    reps,kernel=closure(gens)
    assert len(reps)==21504 and len(extra_reps)==10752
    tab = "\n".join([f"{len(reps)} {len(kernel)} {len(gens)}",
                     *[" ".join(map(str,g)) for g in reps],*[str(x) for x in kernel],
                     *[" ".join(map(str,g)) for g in gens]])+"\n"
    print("signed closure and pair equivariance checked",file=__import__("sys").stderr,flush=True)
    with TemporaryDirectory(prefix="p05_n33_spin_reduced_") as tmp:
        root=Path(tmp)
        ctl=fcontrol(C,gens,root)
        print("literal terminal contraction control checked",file=__import__("sys").stderr,flush=True)
        exe=root/"fold"
        subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_suffix(".cpp")),
                        "-o",str(exe)],check=True)
        out = root/"poly-folded.bin"
        avail=D.O.DISK_CAP-D.O.outside_bytes(base,base/"unused")
        quota=max(0,avail-len(tab.encode())-1024**2)
        proc=subprocess.run([str(exe),str(bp),str(out),str(quota)],input=tab,text=True,capture_output=True)
        if proc.returncode:
            raise RuntimeError(f"native refold failed: {proc.stderr.strip()}")
        txt=proc.stdout
        stats=json.loads(txt)
        hist=np.asarray(stats["histogram"],dtype=np.int64)
        words=sum(int(hist[b,r])*S.weight(int(b),int(r),4,9) for b,r in zip(*np.nonzero(hist)))
        assert int(hist.sum())==stats["output_terms"]
        complete=stats["written_terms"]==stats["output_terms"]
        if complete:
            assert np.array_equal(hist,S.histogram(out))
        if opt.save_table:
            assert len(tab.encode())+out.stat().st_size<=avail
            opt.save_table.write_text(tab)
        if opt.save_fold and complete:
            assert len(tab.encode())+out.stat().st_size<=avail
            opt.save_fold.write_bytes(out.read_bytes())
        print(json.dumps(dict(schema="p05-n33-signed-spin-fold-v1",
              bound_direct_receipt_sha256=DIRECT_HASH, bound_B_sha256=B_HASH,
              signed_generator_count=len(gens), underlying_group_order=len(reps),
              extra_only_underlying_order=len(extra_reps),extra_only_kernel_dimension=len(extra_kernel),
              diagonal_kernel_dimension=len(kernel),diagonal_kernel_masks=kernel,
              diagonal_signed_group_order=len(reps)*2**len(kernel),
              verified_pair_table_sha256=ph, pair_tests=sum(len(x) for x in ax)*len(gens),
              signed_table_sha256=sha256(tab.encode()).hexdigest(),
              terminal_control=ctl,stats=stats,folded_B_sha256=D.T.hfile(out) if complete else None,
              A1_pair_words=words, one_power_work_cap=D.O.WORK_CAP,
              preserved_checkpoint_disk_headroom=avail,physical_angular_runs=0
        ),indent=2))


if __name__=="__main__":
    main()
