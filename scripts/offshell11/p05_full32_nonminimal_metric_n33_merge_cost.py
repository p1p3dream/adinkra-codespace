#!/usr/bin/env python3
"""Certify N33 merged-prefix support and pair-word costs, without writing a merged file."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess

import numpy as np

import p05_full32_nonminimal_metric_n33_split_cost as S

D = S.D
P = D.P
OLD = "69dad3f06c073900ee62dfbd1d6b4b961e577c9236b248fc5e3fbada7fbe0316"


def dist(b, r):
    return b + abs(r-6), (4-b) + abs(r-2)


def check_pair_table():
    a = D.A
    folder, fn = "h_spinor_1760_physical_join_v1", "device_report.json.basis.bin"
    src = a.R / folder / fn
    assert D.T.hfile(src) == a.BINDS[f"{folder}/{fn}"]
    gamma = a.load(folder,16392,(11,32,32),"i1",b"H1760MJ1",fn).astype(np.int64)
    tab, dims = D.V.build(gamma)
    rows = tab.splitlines()
    ngrp, nker = map(int, rows[0].split())
    end = 1 + 32*ngrp + nker + 2 + sum(dims)
    tab_hash = D.sha256(("\n".join(rows[:end])+"\n").encode()).hexdigest()
    start = 1 + 32*ngrp + nker
    assert int(rows[start]) == dims[0]
    c = Counter()
    for row in rows[start+1:start+1+dims[0]]:
        x,y,v,w,_ = map(int,row.split())
        assert (x<16)!=(v<16) and (y<16)!=(w<16)
        c[x,y] += 1
    assert len(c)==1024 and set(c.values())=={9}
    return tab_hash


def census(exe, files, lengths):
    s = subprocess.run([str(exe),*map(str,files)],
                       input=" ".join(map(str,lengths))+"\n",
                       check=True,text=True,capture_output=True).stdout
    h = { (b,r):(yes,no,visits)
          for b,r,yes,no,visits in (map(int,row.split()) for row in s.splitlines())}
    assert sum(v[2] for v in h.values()) == sum(lengths)
    return h


def test_small(exe, root):
    from random import Random
    rand = Random(93)
    pool = []
    for _ in range(120):
        slots = rand.sample(range(32),8)
        ls = sorted(rand.randrange(32) for _ in range(3))
        k = sum(1<<i for i in slots) | sum(l<<(32+5*i) for i,l in enumerate(ls))
        k |= rand.randrange(32)<<47
        pool.append(k)
    assert len(set(pool)) == len(pool)
    inputs = [
        {k: rand.randrange(1,P) for k in rand.sample(pool[1:],70)}
        for _ in range(5)
    ]
    # Seal one cancellation plus least one key common to three lists.
    inputs[0][pool[0]] = 3
    inputs[1][pool[0]] = 5
    inputs[2][pool[0]] = P-8
    totals, visits = Counter(), Counter()
    files = []
    for i,d in enumerate(inputs):
        f = root/f"control-{i}"
        f.write_bytes(b"".join(D.T.ITEM.pack(k,c) for k,c in sorted(d.items())))
        files.append(f)
        totals.update(d)
        visits.update(d.keys())
    ref = {}
    for k,c in totals.items():
        x = tuple((k>>j)&31 for j in (32,37,42,47))
        sig = (sum(v<16 for v in x),(k&65535).bit_count())
        h = ref.setdefault(sig,[0,0,0])
        h[0 if c%P else 1] += 1
        h[2] += visits[k]
    h = census(exe,files,list(map(len,inputs)))
    assert h == {k:tuple(v) for k,v in ref.items()}
    return dict(runs=len(inputs),input_records=sum(visits.values()),
                cancelled_keys=sum(v[1] for v in h.values()))


def pairs_oc(b,r):
    groups = ((b,-1,0),(4-b,1,0),(r,0,-1),(8-r,0,1))
    for i,j in combinations_with_replacement(range(4),2):
        nx,db,dr = groups[i]
        ny,eb,er = groups[j]
        n = comb(nx,2) if i==j else nx*ny
        if n:
            yield dist(b+db+eb,r+dr+er),9*n


def a1_cost(hist, reached=4):
    out = dict(ordinary_only=0, common=0, flipped_only=0)
    for b,r in zip(*np.nonzero(hist)):
        b,r = int(b),int(r)
        for (o,f), cost in pairs_oc(b,r):
            key = ("common" if o<=reached and f<=reached else
                   "ordinary_only" if o<=reached else "flipped_only" if f<=reached else None)
            if key:
                out[key] += int(hist[b,r])*cost
    return out


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--workdir",type=Path,required=True)
    base = ap.parse_args().workdir.resolve()
    assert not (base/"exclusive.lock").exists()
    r = D.R.DIR/"p05_full32_nonminimal_metric_n33_ind-20261203.json"
    assert D.T.hfile(r)==OLD
    d = json.loads(r.read_text())
    assert check_pair_table() == d["angular_table_sha256"]
    c = d["read_only_split_cost"]["checkpoint"]
    stage = base/"A1"
    manifest = stage/"manifest"
    assert D.T.hfile(manifest)==c["manifest_sha256"]
    files = [stage/x["name"] for x in c["runs"]]
    lengths = [x["terms"] for x in c["runs"]]
    for f,t,x in zip(files,lengths,c["runs"]):
        assert f.stat().st_size==12*t and D.T.hfile(f)==x["sha256"]
    with TemporaryDirectory(prefix="p05_n33_merge_control_") as tmp:
        root = Path(tmp)
        exe = root/"merge_cost"
        subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_suffix(".cpp")),
                        "-o",str(exe)],check=True)
        control = test_small(exe,root)
        h = census(exe,files,lengths)
    assert D.T.hfile(manifest)==c["manifest_sha256"] and not (base/"exclusive.lock").exists()
    out = {}
    rows = []
    for (b,r),(yes,no,visits) in sorted(h.items()):
        o,f = dist(b,r)
        assert o<=4 and o+f>=8
        cls = "common" if f<=4 else "ordinary_only"
        if cls=="common":
            assert o==f==4 and 2<=r<=6 and b==r-2
        wo, wf = S.weight(b,r,2,9), S.weight(4-b,8-r,2,9)
        assert cls=="common" or wf==0
        v = out.setdefault(cls,Counter())
        row = dict(bad=b,theta_active=r,ordinary_distance=o,flipped_distance=f,
                   support_class=cls, surviving_keys=yes,cancelled_keys=no,run_records=visits,
                   ordinary_A2_words=yes*wo,flipped_A2_words=yes*wf)
        rows.append(row)
        v.update({a:x for a,x in row.items() if a not in
                  ("bad","theta_active","ordinary_distance","flipped_distance","support_class")})
    o2 = sum(x["ordinary_A2_words"] for x in out.values())
    assert sum(x["run_records"] for x in out.values()) == sum(lengths)
    assert 0 < o2 <= c["summed_A2_pair_words_if_runs_remain_unmerged"]
    bp = base/"poly-B.bin"
    assert D.T.hfile(bp)==d["read_only_split_cost"]["input_sha256"]
    hb = S.histogram(bp)
    hp = S.histogram(bp,c["committed_range"][1])
    assert (hp<=hb).all()
    x,y = a1_cost(hp),a1_cost(hb)
    assert x["ordinary_only"]+x["common"] == c["committed_pair_words"]
    assert y["ordinary_only"]+y["common"] == d["read_only_split_cost"]["exact_pair_words"]
    nflip = sum(int(hb[b,r]) for b,r in zip(*np.nonzero(hb)) if dist(int(b),int(r))[1]<=6)
    have = D.O.outside_bytes(base,base/"unused")
    headroom = D.O.DISK_CAP-have
    count = sum(x["surviving_keys"] for x in out.values())
    w = D.O.WORK_CAP
    print(json.dumps(dict(
         schema="p05-n33-readonly-merged-prefix-v1", bound_direct_receipt_sha256=OLD,
         bound_manifest_sha256=c["manifest_sha256"], source_runs=len(files), source_run_records=sum(lengths),
         source_run_sha256={x["name"]:x["sha256"] for x in c["runs"]},
         bound_pair_table_sha256=d["angular_table_sha256"], reduced_merge_control=control,
         committed_input_range=c["committed_range"], surviving_keys=count,
         cancelled_keys=sum(x["cancelled_keys"] for x in out.values()),
         merged_file_bytes_if_materialized=12*count, counts_by_support_class=out,
         ordinary_A2_pair_words=o2, ordinary_A2_min_work_tiles=(o2+w-1)//w,
         flipped_A2_words_from_shared_prefix=out["common"]["flipped_A2_words"],
         exact_A1_words_on_B_partition=y, exact_A1_words_on_committed_B_prefix=x,
         full_flipped_A1_input_records=nflip, full_flipped_A1_words=y["common"]+y["flipped_only"],
         flipped_A1_words_saved_by_reusing_common_prefix=x["common"],
         flipped_A1_words_remaining=y["common"]+y["flipped_only"]-x["common"],
         preserved_workdir_bytes=have, disk_headroom_bytes=headroom,
         disk_headroom_after_existing_reserve_bytes=headroom-D.RESERVE,
         support_strata=rows, physical_operator_launches=0, merged_file_written=False
    ),indent=2))


if __name__=="__main__":
    main()
