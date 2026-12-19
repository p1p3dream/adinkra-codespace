#!/usr/bin/env python3
"""Independently replay the GPU source basis on literal root and normal rows."""

from argparse import ArgumentParser
from hashlib import file_digest,sha256
import json
from pathlib import Path

import numpy as np
from check_frozen_pair_fourform_canary import field_matmul
from seal_frozen_opposite_pair_membership import elimination

from seal_frozen_universal_pair_kernels import solve


def sha(raw):
    return sha256(raw).hexdigest()

def sha_file(path):
    with path.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()


def streaming_normal(U,x,off,is_normal,p,want):
    """Find the exact normal kernel without a dense normal-row bank."""
    ids=np.flatnonzero(is_normal)
    n=U.shape[1]
    limit=n-want
    assert 0<=limit<=n

    def evaluate(rows):
        starts=off[rows]
        span=off[rows+1]-starts
        upto=np.r_[0,np.cumsum(span)]
        j=np.repeat(starts-upto[:-1],span)+np.arange(upto[-1])
        z=x[j]
        return np.add.reduceat(z["val"].astype(np.int64)[:,None]*U[z["col"]],upto[:-1],axis=0)%p

    def compact(M):
        R,piv=elimination(M,p)
        assert len(piv)<=limit
        return R[:len(piv)],piv

    rng=np.random.default_rng(386295)
    probe=np.sort(rng.choice(ids,size=min(len(ids),2*n+64),replace=False))
    R,piv=compact(evaluate(probe))
    if len(piv)<limit:
        # Only add genuinely new row-space directions. Batch size caps host
        # memory and the compact row space never exceeds the highest count.
        for k in range(0,len(ids),2048):
            Q=evaluate(ids[k:k+2048])
            if len(piv):
                Q=(Q-field_matmul(Q[:,piv],R,p))%p
            Q=Q[np.any(Q,axis=1)]
            if len(Q):
                R,piv=compact(np.vstack((R,Q)))
            if len(piv)==limit:
                break
    assert len(piv)==limit
    free=sorted(set(range(n))-set(piv))
    V=np.zeros((n,len(free)),dtype=np.int64)
    V[free,np.arange(len(free))]=1
    V[piv]=(-R[:,free])%p
    return V,limit


def check(source, run, stream=False):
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
    assert all(sha_file(run/k)==v for k,v in a["inputs"].items())
    stat=json.loads(text[3])
    assert stat["simple_raising_residual"]==0
    m,n=a["rows"],a["columns"]
    assert (stat["rows"],stat["columns"])==(m,n)
    projected_hash=sha_file(run/"projected.bin")
    assert text[4].split()==[projected_hash,"projected.bin"]
    assert (run/"projected.bin").stat().st_size==2*m*n
    X=np.memmap(run/"projected.bin",mode="r",dtype="<u2",shape=(m,n))
    assert int(X.max())<p
    # A linear row sketch is sufficient for a lower bound.  It reaches the
    # independent Weyl count, so no nonconstructive completeness is needed.
    seed=np.random.default_rng(81030+int(g))
    size=2*n+1
    sketch=np.zeros((size,n),dtype=np.int64)
    bucket=seed.integers(0,size,m)
    scale=seed.integers(1,p,(m,1))
    for i in range(0,m,8192):
        j=min(m,i+8192)
        np.add.at(sketch,bucket[i:j],X[i:j]*scale[i:j])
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
    if stream:
        coeff,normal_rank=streaming_normal(U,x,off,is_normal,p,a["polynomial_dimension"])
    else:
        R=np.zeros((int(is_normal.sum()),len(piv)),dtype=np.int64)
        for i in range(0,len(op),2048):
            j=min(len(op),i+2048)
            z=x[off[i]:off[j]]
            V0=np.add.reduceat(z["val"].astype(np.int64)[:,None]*U[z["col"]],off[i:j]-off[i],axis=0)%p
            assert not V0[~is_normal[i:j]].any()
            R[ix[i:j][is_normal[i:j]]]=V0[is_normal[i:j]]
        normal=rr(R,len(piv))
        assert normal["nullity"]==a["polynomial_dimension"]
        normal_rank=normal["rank"]
        coeff=np.zeros((len(piv),normal["nullity"]),dtype=np.int64)
        for i,col in enumerate(normal["kernel_sparse_columns"]):
            for j,v in col:
                coeff[j,i]=v
        assert not ((R@coeff)%p).any()
    V=np.empty((m,coeff.shape[1]),dtype="<u2")
    for i in range(0,m,8192):
        j=min(m,i+8192)
        V[i:j]=field_matmul(U[i:j],coeff,p)
    if stream:
        # The certificate checks every literal raising and normal row,
        # including all those omitted from the rank-discovery sample.
        for i in range(0,len(op),2048):
            j=min(len(op),i+2048)
            z=x[off[i]:off[j]]
            W=np.add.reduceat(z["val"].astype(np.int64)[:,None]*V[z["col"]],off[i:j]-off[i],axis=0)%p
            assert not W.any(),f"nonzero literal residual in rows {i}:{j}"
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
        assert rr(change,coeff.shape[1])["rank"]==coeff.shape[1]
        assert np.array_equal((Z@change)%p,V)
    lift=V.astype("<u2").tobytes()
    with (run/"polynomial.bin").open("xb") as dst:
        dst.write(lift)
    receipt={"schema":"11d-frozen-opposite-pair-GPU-polynomial-frame-v1",
             "plan_sha256":sha(plan),"gpu_executable_sha256":text[2].split()[0],"device":stat,
             "worker_wall_seconds":wall[0] if wall else None,
             "projected_source_sha256":projected_hash,"polynomial_frame_sha256":sha(lift),
             "all_independent_literal_rows_replayed":len(op),"ungated_rank":len(piv),
             "normal_rank":normal_rank,"polynomial_rank":coeff.shape[1],
             "exact_field_change_of_basis_verified":independent_basis,
             "rank_matches_independent_characteristic_zero_ceiling":True,
             "rational_frame_reconstructed":False}
    (run/"verified.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(receipt,flush=True)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("run",type=Path)
    p.add_argument("--stream-normal",action="store_true")
    a=p.parse_args()
    check(a.source,a.run,a.stream_normal)
