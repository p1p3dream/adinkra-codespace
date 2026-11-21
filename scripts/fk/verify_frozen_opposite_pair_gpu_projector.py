#!/usr/bin/env python3
"""Independently replay the GPU source basis on literal root and normal rows."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from seal_frozen_universal_pair_kernels import solve


def sha(raw):
    return sha256(raw).hexdigest()


def check(source, run):
    plan=(run/"plan.json").read_bytes()
    a=json.loads(plan)
    p=257
    assert a["prime"]==p
    g=str(a["grade"])
    record=(source/"manifest.json").read_bytes()
    assert sha(record)==a["source_stage_sha256"]
    band=json.loads(record)["bands"][g]
    assert a["ungated_dimension"]==band["ungated_dimension"]
    assert a["polynomial_dimension"]==band["polynomial_dimension"]
    label=(source/f"g{g}.labels.json").read_bytes()
    assert sha(label)==a["source_labels_sha256"]
    signs=(source/f"g{g}.coo").read_bytes()
    assert sha(signs)==band["matrix_sha256"]
    x=np.frombuffer(signs,dtype=[("row","<u4"),("col","<u4"),("val","<i4")])
    assert len(x)==band["signed_entries"]
    op=np.array([r for r,*_ in json.loads(label)["rows"]])
    assert len(op)==band["rows"]
    lines=(run/"gpu.log").read_text().splitlines()
    wall=[float(y.split("=")[1]) for y in lines if y.startswith("worker_wall_seconds=")]
    assert len(wall)<=1
    text=[y for y in lines if not y.startswith("worker_wall_seconds=")]
    assert len(text)==5 and text[0].split()==[a["inputs"]["input.bin"],"input.bin"]
    assert text[1].split()==[a["inputs"]["plan.bin"],"plan.bin"]
    assert all(sha((run/k).read_bytes())==v for k,v in a["inputs"].items())
    stat=json.loads(text[3])
    assert stat["simple_raising_residual"]==0
    m,n=a["rows"],a["columns"]
    assert (stat["rows"],stat["columns"])==(m,n)
    wire=(run/"projected.bin").read_bytes()
    assert text[4].split()==[sha(wire),"projected.bin"]
    X=np.frombuffer(wire,dtype="<u2").astype(np.int64).reshape(m,n)
    assert int(X.max())<p
    # A linear row sketch is sufficient for a lower bound.  It reaches the
    # independent Weyl count, so no nonconstructive completeness is needed.
    seed=np.random.default_rng(81030+int(g))
    size=2*n+1
    sketch=np.zeros((size,n),dtype=np.int64)
    np.add.at(sketch,seed.integers(0,size,m),X*seed.integers(1,p,(m,1)))
    def rr(M,num):
        return solve([{int(j):int(c[j]) for j in np.flatnonzero(c)} for c in M%p],num,p)
    projected=rr(sketch,n)
    assert projected["rank"]==a["ungated_dimension"]
    free=set(projected["free_columns"])
    piv=[j for j in range(n) if j not in free]
    U=X[:,piv]
    # Check the normalized GPU output against the independent unnormalized
    # integer COO, including every separating normal test row.
    x=np.sort(x,order=["row","col"])
    row,count=np.unique(x["row"],return_counts=True)
    assert np.array_equal(row,np.arange(len(op))) and int(count.max())*int(np.abs(x["val"].astype(np.int64)).max())*(p-1)<2**63
    off=np.r_[0,np.cumsum(count)]
    is_normal=op>=4
    ix=np.cumsum(is_normal)-1
    R=np.zeros((int(is_normal.sum()),len(piv)),dtype=np.int64)
    for i in range(0,len(op),2048):
        j=min(len(op),i+2048)
        z=x[off[i]:off[j]]
        V0=np.add.reduceat(z["val"][:,None]*U[z["col"]],off[i:j]-off[i],axis=0)%p
        assert not V0[~is_normal[i:j]].any()
        R[ix[i:j][is_normal[i:j]]]=V0[is_normal[i:j]]
    normal=rr(R,len(piv))
    assert normal["nullity"]==a["polynomial_dimension"]
    coeff=np.zeros((len(piv),normal["nullity"]),dtype=np.int64)
    for i,col in enumerate(normal["kernel_sparse_columns"]):
        for j,v in col:
            coeff[j,i]=v
    V=(U@coeff)%p
    assert not ((R@coeff)%p).any()
    # In the independently constructed CPU basis, the free-coordinate rows
    # are an identity matrix; they give the exact change of basis on V.
    independent_basis="fields" in band
    if independent_basis:
        ref=band["fields"][str(p)]
        Z=np.zeros_like(V)
        for i,col in enumerate(ref["kernel_sparse_columns"]):
            for j,v in col:
                Z[j,i]=v
        change=V[ref["free_columns"]]
        assert rr(change,normal["nullity"])["rank"]==normal["nullity"]
        assert np.array_equal((Z@change)%p,V)
    lift=V.astype("<u2").tobytes()
    with (run/"polynomial.bin").open("xb") as dst:
        dst.write(lift)
    receipt={"schema":"11d-frozen-opposite-pair-GPU-polynomial-frame-v1",
             "plan_sha256":sha(plan),"gpu_executable_sha256":text[2].split()[0],"device":stat,
             "worker_wall_seconds":wall[0] if wall else None,
             "projected_source_sha256":sha(wire),"polynomial_frame_sha256":sha(lift),
             "all_independent_literal_rows_replayed":len(op),"ungated_rank":len(piv),
             "normal_rank":normal["rank"],"polynomial_rank":normal["nullity"],
             "exact_field_change_of_basis_verified":independent_basis,
             "rank_matches_independent_characteristic_zero_ceiling":True,
             "rational_frame_reconstructed":False}
    (run/"verified.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(receipt,flush=True)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("run",type=Path)
    a=p.parse_args()
    check(a.source,a.run)
