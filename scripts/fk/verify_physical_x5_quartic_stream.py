#!/usr/bin/env python3
"""Authenticate resident highest-X5 quartic shards, including pilot parity."""

import argparse
from pathlib import Path
import json
import hashlib
import numpy as np

from check_primal_cubic_stream_replay import load_shard,DIGEST,PRIMES,require
from certify_physical_x5_joint_block_minor import READOUT

ROWS=6*1001*32


def sha(x):
    return hashlib.sha256(x).hexdigest()


def read(path):
    report=json.loads(path.read_bytes())
    require(report["schema"]=="11d-primal-physical-x5-highest-quartic-pbw-sketch-shard-v1"
            and report["event"]=="quartic_shard_published","bad quartic schema")
    g,a,b,total=[report[k] for k in ("group","word_start","word_end_exclusive","word_count_total")]
    require(0<=g<44 and 0<=a<b<=total and report["next_word"]==b,"incomplete interval")
    require(path.name==f"quartic-g{g:02}-w{a:05}-{b:05}.json","filename does not bind interval")
    require(report["resident_quartic_hook"] and report["physical_x5_readout_sha256"]==READOUT
        and report["integer_plan_input_scale"]==8 and report["integer_plan_denominator"]==32,
        "wrong post-hook routing")
    require(report["rows_per_column"]==ROWS and tuple(report["primes"])==PRIMES
            and report["row_layout"]=="prime-column-row-gaussian-u32-le","wrong row layout")
    cols=report["ordinals"]
    require(1<=len(cols)<=3 and cols==sorted(set(cols)) and all(0<=i<77 for i in cols),"wrong columns")
    require(all(DIGEST.fullmatch(report[k]) for k in (
        "source_group_sha256","source_pbw_plan_sha256","plan_sha256","rows_sha256")),"bad digest")
    require(len(report["source_sha256_by_lane"])==len(report["raw_terms_by_lane"])==len(cols)
            and all(DIGEST.fullmatch(v) for v in report["source_sha256_by_lane"])
            and all(isinstance(v,int) and v>=0 for v in report["raw_terms_by_lane"]),
            "bad source transcript")
    raw=path.with_suffix(".rows").read_bytes()
    require(sha(raw)==report["rows_sha256"] and len(raw)==3*len(cols)*ROWS*8,"bad residue bytes")
    array=np.frombuffer(raw,dtype="<u4").reshape(3,len(cols),ROWS,2)
    require(all((array[i]<p).all() for i,p in enumerate(PRIMES)),"out of field")
    require(np.count_nonzero(array.any(axis=-1))==report["nonzero"],"nonzero count differs")
    return report,array


def same_inputs(a,b,keys):
    require(all(a[key]==b[key] for key in keys),"replays consumed different original source")


def partition(whole,parts):
    meta,full=read(whole)
    at=meta["word_start"]
    buf=np.zeros(full.shape,dtype=np.uint32)
    count=[0]*len(meta["ordinals"])
    keys=("group","ordinals","word_count_total","source_group_sha256","source_pbw_plan_sha256")
    for path in sorted(parts,key=lambda p:json.loads(p.read_bytes())["word_start"]):
        m,v=read(path)
        same_inputs(m,meta,(*keys,"plan_sha256"))
        require(m["word_start"]==at,"split overlap or gap")
        at=m["word_end_exclusive"]
        count=[a+b for a,b in zip(count,m["raw_terms_by_lane"],strict=True)]
        for i,p in enumerate(PRIMES):
            buf[i]=(buf[i]+v[i])%p
    require(at==meta["word_end_exclusive"] and count==meta["raw_terms_by_lane"]
            and np.array_equal(buf,full),"split residues differ from whole")
    return {"ords":meta["ordinals"],"group":meta["group"],"plan_sha256":meta["plan_sha256"],
            "gaussian_residues_checked":full.size//2,"raw_terms_by_lane":count,
            "whole_pair_sha256":meta["rows_sha256"],
            "separate_checks":[sha(p.read_bytes()) for p in parts]}


def pilot(a):
    meta,full=read(a.whole)
    ref=json.loads(a.oracle.read_bytes())
    require(meta["ordinals"]==[0] and meta["group"]==0 and
        meta["word_start"]==0 and meta["word_end_exclusive"]==meta["word_count_total"]==ref["words"]==6,
        "not complete column zero")
    require(meta["source_sha256_by_lane"]==[ref["raw_source_transcript"]]
            and meta["raw_terms_by_lane"]==[ref["raw_source_terms"]]==[48048]
            and meta["source_pbw_plan_sha256"]==ref["source_pbw_plan_sha256"],"source oracle mismatch")
    for i,p in enumerate(PRIMES):
        z=next(x for x in ref["fields"] if x["prime"]==p)
        require(z["dense_sketch_rows"]==ROWS and sha(full[i,0].tobytes())==z["dense_sketch_sha256"]
                and np.count_nonzero(full[i,0].any(axis=-1))==z["dense_sketch_nonzero"],
                "GPU quartic differs from exact CPU oracle")
    keys=("group","ordinals","word_count_total","source_group_sha256","source_pbw_plan_sha256")
    partition_replay=partition(a.whole,a.parts)
    historic={}
    for kind,pair in (("leading",a.leading),("cubic",a.cubic)):
        m,v=load_shard(pair[0],kind,physical_x5=True)
        old,u=load_shard(pair[1],kind,physical_x5=True)
        same_inputs(m,meta,(*keys,"source_sha256_by_lane","raw_terms_by_lane"))
        same_inputs(m,old,(*keys,"source_sha256_by_lane","raw_terms_by_lane","plan_sha256",
                            "word_start","word_end_exclusive"))
        require(np.array_equal(u,v),f"fusing quartic changed {kind}")
        historic[kind]=m["rows_sha256"]
    return {"schema":"11d-physical-x5-resident-quartic-cuda-pilot-v1",
            "plan_sha256":meta["plan_sha256"],"readout_sha256":READOUT,
            "quartic_residues_checked":ROWS*len(PRIMES),"full_rows_sha256":meta["rows_sha256"],
            "cpu_oracle_sha256":sha(a.oracle.read_bytes()),"source_terms":48048,
            "partition_replay":partition_replay,
            "fused_leading_and_cubic_match_original":historic,
            "split_shard_hashes":[sha(p.read_bytes()) for p in a.parts],
            "gpu_kernel_ms":meta["cuda_kernel_ms"],"fused_wall_ms":meta["wall_ms"],
            "scope":"Column zero, all six PBW words, highest X5 and all six source gauge degrees."}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("oracle",type=Path)
    p.add_argument("whole",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--parts",type=Path,nargs="+",required=True)
    p.add_argument("--leading",type=Path,nargs=2,required=True)
    p.add_argument("--cubic",type=Path,nargs=2,required=True)
    a=p.parse_args()
    assert len(a.parts)>=2
    z=pilot(a)
    a.output.write_text(json.dumps(z,indent=2)+"\n")
    print(z)
