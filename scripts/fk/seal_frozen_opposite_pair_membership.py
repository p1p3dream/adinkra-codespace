#!/usr/bin/env python3
"""Rank the complete frozen curvature packet and its independently normalized target."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


SIZES={"Einstein":(930,68,17,36),"Rarita":(2663,176,42,96)}
SCHEMAS=(
    "11d-frozen-opposite-pair-literal-metric-separating-rows-v1",
    "11d-frozen-opposite-pair-literal-fourform-separating-rows-v1",
    "11d-frozen-opposite-pair-literal-strict-Rarita-rows-v1",
)


def elimination(M,p):
    A=np.array(M,dtype=np.int64,copy=True)
    if A.shape[0] == 0:
        return A,[]
    assert np.all((0<=A)&(A<p)) and (p-1)**2<2**62
    r=0
    pivot=[]
    for j in range(A.shape[1]):
        free=np.flatnonzero(A[r:,j])
        if not len(free):
            continue
        i=int(free[0])+r
        if i!=r:A[[r,i]]=A[[i,r]]
        v=A[r]*pow(int(A[r,j]),-1,p)%p
        fac=A[:,j].copy()
        A=(A-fac[:,None]*v[None,:])%p
        A[r]=v
        pivot.append(j)
        r+=1
        if r==len(A):
            break
    assert np.array_equal(A[:,pivot],np.eye(len(A),r,dtype=np.int64))
    return A,pivot


def determinant(A,p):
    A=np.array(A,dtype=np.int64,copy=True)
    assert A.shape==(len(A),len(A))
    out=1
    for j in range(len(A)):
        k=np.flatnonzero(A[j:,j])
        if not len(k):
            return 0
        i=j+int(k[0])
        if i!=j:
            A[[i,j]]=A[[j,i]]
            out=-out
        v=int(A[j,j])
        out=out*v%p
        q=A[j+1:,j]*pow(v,-1,p)%p
        A[j+1:,j:]=(A[j+1:,j:]-q[:,None]*A[j,None,j:])%p
    return int(out%p)


def seal(packet,target,inventory,linear=False):
    raw=[(packet/d/"receipt.json").read_bytes() for d in ("metric","fourform","rarita")]
    rec=list(map(json.loads,raw))
    assert [r["schema"] for r in rec]==list(SCHEMAS)
    for k in ("source_bands","source_hashes","sector"):
        assert all(t[k]==rec[0][k] for t in rec)
    metric,g4,rarita=rec
    sec=metric["sector"]
    expect,nM,nG,nR=SIZES[sec]
    assert rarita["complete_selected_Rarita_row_set"] and rarita["literal_potential_kept_before_D"]
    inv=inventory.read_bytes()
    data_inv=json.loads(inv)
    if linear:
        assert data_inv["schema"]=="11d-frozen-universal-linear-sector-inventory-v1"
        expect={"Rarita":1864,"Einstein":628}[sec]
        vi=next(x for x in data_inv["cases"]
                if (x["sector"],x["multiplier_momentum_degree"])==(sec,1))
        wanted=sorted((v["PBW_degree"],k,v["covariant_inputs"]) for k,block in vi["packets"].items()
                      for v in block["matter"]["bands"] if v["covariant_inputs"])
        # Unlike the historical quadratic seals, the linear packet needs
        # a dedicated provenance ledger, binding every unprojected gate.
        prov=json.loads((packet/"linear-provenance.json").read_bytes())
        from seal_frozen_rarita_linear_sources import seal as source_seal
        assert prov==source_seal(inventory,sec)
        assert prov["linear_inventory_sha256"]==sha256(inv).hexdigest()
        assert prov["source_bands"]==metric["source_bands"] and prov["source_hashes"]==metric["source_hashes"]
    else:
        vi=next(x for x in data_inv["packets"] if (x["sector"],x["exponent"])==(sec,2))
        wanted=sorted((v["PBW_degree"],k,v["exact_polynomial_covariant_dimension"])
                      for k,blocks in vi["carriers"].items() for v in blocks)
    assert [list(x[:2]) for x in wanted]==metric["source_bands"] and sum(x[-1] for x in wanted)==expect
    t=target.read_bytes()
    data=json.loads(t)
    assert data["schema"]=="11d-frozen-opposite-pair-independent-universal-target-rows-v1"
    assert data["inputs"]["fourform_labels"]==g4["readout_sha256"]
    assert data["inputs"]["rarita_labels"]==rarita["readout_sha256"]==metric["readout_sha256"]
    assert data["reference_phase_and_orientation_controls"]["bad_without_transpose_descendant"]>0
    p=data["prime"]
    s=str(p)
    rhs=data["sections"][sec]
    names=("metric","fourform","rarita")
    blocks=[]
    for d,n,r in zip(names,(nM,nG,nR),rec,strict=True):
        fr=r["fields"][s]
        raw_rows=(packet/d/f"rows-{p}.json").read_bytes()
        assert fr["matrix_sha256"]==sha256(raw_rows).hexdigest() and fr["columns"]==expect
        drows=json.loads(raw_rows)
        assert len(drows)==n and len(rhs[d+"_matter_packet"])==n
        B=np.zeros((n,expect),dtype=np.int64)
        for i,row in enumerate(drows):
            for j,v in row.items():
                k=int(j)
                assert 0<=k<expect and 0<v<p
                B[i,k]=v
        blocks.append(B)
    M=np.vstack(blocks)
    y=np.array([b for key in names for b in rhs[key+"_matter_packet"]],dtype=np.int64)
    assert not y[:nM].any() and y[nM:].any()
    rank_M=len(elimination(blocks[0],p)[1])
    rank_MG=len(elimination(np.vstack(blocks[:2]),p)[1])
    _,piv=elimination(M,p)
    E,apiv=elimination(np.column_stack((M,y)),p)
    r=len(piv)
    r_aug=len(apiv)
    row_piv=elimination(M[:,piv].T,p)[1]
    det=determinant(M[np.ix_(row_piv,piv)],p)
    assert len(row_piv)==r and det
    witness=None
    consistent=r==r_aug
    if consistent:
        assert piv==apiv and not E[r:,-1].any()
        x=np.zeros(expect,dtype=np.int64)
        x[piv]=E[:r,-1]
        assert np.array_equal(M@x%p,y)
        witness=[[int(j),int(x[j])] for j in np.flatnonzero(x)]
    exact_M=metric["partial_source_metric_rank_over_Qi"]
    assert exact_M is None or exact_M==rank_M==sum(metric["metric_upper_bound_by_PBW_grade"].values())
    # If every matter row is hit after requiring zero metric, a characteristic-
    # zero surjection follows from the literal field minor and the proven metric
    # rank ceiling. No reconstruction of a coefficient vector is needed.
    proved=exact_M is not None and r-rank_M==nG+nR
    if proved:assert consistent
    record=dict(schema="11d-frozen-opposite-pair-complete-physical-membership-v1",sector=sec,prime=p,
                source_count=expect,source_bands=wanted,metric_rows=nM,fourform_rows=nG,rarita_rows=nR,
                metric_rank_field=rank_M,metric_rank_over_Qi=exact_M,rank_joint_metric_fourform=rank_MG,
                rank_joint_all_curvatures=r,rank_with_target=r_aug,
                joint_rank_witness=dict(rows=row_piv,columns=piv,determinant_mod_p=det),
                arbitrary_matter_surjection_at_zero_metric_over_Qi=proved,
                exact_target_membership_over_Qi=True if proved else None,
                normalized_target_membership_in_tested_field=consistent,
                sparse_source_witness_at_tested_prime=witness,
                input_sha256=dict(target=sha256(t).hexdigest(),source_inventory=sha256(inv).hexdigest(),
                                  curvature_receipts=[sha256(x).hexdigest() for x in raw]),
                independent_off_shell_K_claim=False)
    if linear:
        record.update(schema="11d-frozen-opposite-pair-complete-linear-matter-membership-v1",
                      multiplier_momentum_degree=1,
                      source_provenance_sha256=sha256((packet/"linear-provenance.json").read_bytes()).hexdigest())
    return record


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("packet","target","inventory","out"):
        p.add_argument(k,type=Path)
    p.add_argument("--linear",action="store_true")
    a=p.parse_args()
    z=seal(a.packet,a.target,a.inventory,a.linear)
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True);f.write("\n")
    print({k:v for k,v in z.items() if k.startswith("rank") or k in
           ("sector","exact_target_membership_over_Qi","source_count",
            "normalized_target_membership_in_tested_field")},flush=True)
