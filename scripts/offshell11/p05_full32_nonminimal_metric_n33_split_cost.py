#!/usr/bin/env python3
"""Read-only pair-word census and conservative split bounds for a saved N33 power input."""
import argparse
from pathlib import Path
from math import comb, ceil
import json

import numpy as np

import p05_full32_nonminimal_metric_n33_ind as D


def weight(b, r, reach, per_pair):
    # Classes (size, change of bad special slots, change of active theta count).
    groups = ((b,-1,0), (4-b,1,0), (r,0,-1), (8-r,0,1))
    n = 0
    for i,(s,db,dr) in enumerate(groups):
        for j,(t,eb,er) in enumerate(groups[i:],i):
            if b+db+eb+abs(r+dr+er-6)<=reach:
                n += (comb(s,2) if i==j else s*t)
    return int(n * per_pair)


def histogram(inp, limit=None):
    a = np.memmap(inp, mode="r", dtype=[("key","<u8"),("value","<u4")])
    a = a[:limit]
    hist = np.zeros(45, dtype=np.int64)
    for i in range(0,len(a),200000):
        k = a["key"][i:i+200000]
        b = sum(((k >> (s+4)) & 1) == 0 for s in (32,37,42,47))
        m = (k & 65535).astype(np.uint16)
        # Vectorized popcount without assuming a new NumPy API.
        m -= (m >> 1) & 0x5555
        m = (m & 0x3333) + ((m >> 2) & 0x3333)
        m = (m + (m >> 4)) & 0x0f0f
        r = (m + (m >> 8)) & 31
        hist += np.bincount((9*b+r).astype(np.int64), minlength=45)
    return hist.reshape(5,9)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("reach", type=int)
    parser.add_argument("--partial-stage", type=Path)
    opt = parser.parse_args()
    folder, fn = "h_spinor_1760_physical_join_v1", "device_report.json.basis.bin"
    G = D.A.load(folder, 16392, (11,32,32), "i1", b"H1760MJ1", fn).astype(np.int64)
    full, cnt = D.V.build(G)
    rows = full.splitlines()
    ngrp, nker = map(int, rows[0].split())
    start = 1+32*ngrp+nker
    assert int(rows[start]) == cnt[0]
    pair_counts = np.zeros((32,32), dtype=np.int64)
    for line in rows[start+1:start+1+cnt[0]]:
        x,y,z,t,_ = map(int,line.split())
        assert (x<16)!=(z<16) and (y<16)!=(t<16)
        pair_counts[x,y] += 1
    assert (pair_counts == 9).all()
    hist = histogram(opt.input)
    data = []
    for b,r in zip(*np.nonzero(hist)):
        b,r = int(b),int(r)
        size = int(hist[b,r])
        w = weight(b,r,opt.reach,9)
        data.append(dict(bad=b,theta_active=r,records=size,words_per_record=w,words=size*w))
    n = sum(x["records"] for x in data)
    assert n * 12 == opt.input.stat().st_size
    words = sum(x["words"] for x in data)
    res = dict(input_sha256=D.T.hfile(opt.input), reach=opt.reach, input_terms=n,
               exact_pair_words=words,
               minimum_tiles_if_split_by_2500000000_word_cap=ceil(words/D.O.WORK_CAP),
               strata=data)
    if stage := opt.partial_stage:
        ma = stage/"manifest"
        head, *runs = ma.read_text().splitlines()
        binding, committed, marked_words, _, _, disk_peak, final, count = head.split()
        committed = int(committed)
        assert final == "0" and int(count) == len(runs)
        hc = histogram(opt.input, committed)
        assert sum(int(hc[b,r])*weight(b,r,opt.reach,9)
                   for b,r in zip(*np.nonzero(hc))) == int(marked_words)

        # The old manifest is authoritative. Runs left by the failed transaction
        # do not participate. No writes or operator applications in this audit.
        parts = []
        for row in runs:
            level, rid, size = map(int,row.split())
            f = stage/f"run-{rid}.bin"
            assert f.stat().st_size == size*12
            h = histogram(f)
            work = sum(int(h[b,r])*weight(b,r,opt.reach-2,9) for b,r in zip(*np.nonzero(h)))
            parts.append(dict(name=f.name,level=level,terms=size,
                              next_power_pair_words_unmerged=work,sha256=D.T.hfile(f)))
        have = {d["name"] for d in parts}
        res["checkpoint"] = dict(manifest_sha256=D.T.hfile(ma),binding=binding,
                                 committed_range=[0,committed],committed_pair_words=int(marked_words),
                                 tail_range=[committed,n],tail_pair_words=words-int(marked_words),
                                 committed_stage_peak=int(disk_peak),
                                 runs=parts,uncommitted_files=sorted(f.name for f in stage.glob("run-*.bin")
                                                                    if f.name not in have),
                                 durable_run_bytes=12*sum(d["terms"] for d in parts),
                                 summed_A2_pair_words_if_runs_remain_unmerged=sum(
                                     d["next_power_pair_words_unmerged"] for d in parts))
    print(json.dumps(res,indent=2))


if __name__=="__main__":
    main()
