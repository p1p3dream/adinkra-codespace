#!/usr/bin/env python3
"""Exact Gaussian rank lower bound for the direct ordinary null Weyl test."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

PRIMES=[1073741783,1073741723,1073741719]


def digest(b):
    return sha256(b).hexdigest()


def mul(a,b,p):
    r,i=b
    return ((a[...,0]*r-a[...,1]*i)%p,(a[...,0]*i+a[...,1]*r)%p)


def rank(A,p):
    A=A.copy()
    nr,nc,_=A.shape
    order=list(range(nr)); rows=[]; cols=[]; factors=[]
    for j in range(nc):
        k=len(rows)
        q=np.flatnonzero(np.any(A[k:,j]!=0,axis=1))
        if not len(q):continue
        a=k+int(q[0])
        order[k],order[a]=order[a],order[k]
        A[[k,a]]=A[[a,k]]
        x,y=map(int,A[k,j])
        d=pow((x*x+y*y)%p,-1,p)
        z=mul(A[k],(x*d%p,-y*d%p),p)
        A[k,:,0],A[k,:,1]=z
        fr,fi=A[k+1:,j,:].T.copy()
        tr,ti=A[k,:,0],A[k,:,1]
        for l,v in enumerate(((fr[:,None]*tr[None,:]-fi[:,None]*ti[None,:])%p,
                              (fr[:,None]*ti[None,:]+fi[:,None]*tr[None,:])%p)):
            A[k+1:,:,l]=(A[k+1:,:,l]-v)%p
        rows.append(order[k]);cols.append(j);factors.append((x,y))
    r,i=1,0
    for x,y in factors:r,i=(r*x-i*y)%p,(r*y+i*x)%p
    # Reconstruct the actual selected square minor independently.
    determinant=[r,i]
    return rows,cols,determinant


def main():
    p=ArgumentParser(description=__doc__)
    for k in ("work","sources","schedule","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    schedule_raw=a.schedule.read_bytes()
    schedule=json.loads(schedule_raw)
    words={q["global_ordinal"]:q for q in schedule["columns"]}
    cases={}
    source_hash={}
    for j in range(77):
        f=a.work/f"c{j}.jsonl"
        if not f.is_file():continue
        h=a.sources/f"exact-source-column-{j:02}.json"
        rd=h.read_bytes(); card=json.loads(rd)
        case={row["prime"]:row for row in map(json.loads,f.read_text().splitlines())}
        assert set(case)==set(PRIMES)
        assert card["column"]==j and card["schedule_sha256"]==digest(schedule_raw)
        assert card["producer_reciprocal_sha256"]==words[j]["recoupling_sha256"]
        assert len(card["retained_word_ordinals"])==words[j]["retained_word_count"]
        data={}
        for p in PRIMES:
            row=case[p]
            assert row["column"]==j and row["kind"]=="ordinary-Weyl-scalar-residual"
            assert row["errors"]==0 and row["routes"]==16
            assert 0<=row["source_p0_squared_terms"]<=card["compact_terms"]
            key=row["all_nonzero_rows_by_PBW_degree_0_16"]
            assert len(key)==17 and all(not v for d,v in enumerate(key) if d not in (9,11,13,15))
            packet=(a.work/f"weyl-c{j:02}-p{p}.rows").read_bytes()
            field=np.frombuffer(packet,dtype="<u4").reshape(-1,2).astype(np.int64)
            assert field.shape==(4096,2) and np.all(field<p)
            if not sum(key):assert not np.any(field)
            data[p]=row,field,digest(packet)
        cases[j]=data
        source_hash[j]=digest(rd)
    assert cases
    cols=sorted(cases)
    field_ranks=[]
    for p in PRIMES:
        A=np.stack([cases[j][p][1] for j in cols],axis=1)
        rows,columns,det=rank(A,p)
        x=A[np.ix_(rows,columns)]; k=len(columns)
        # Independent elimination on just the selected minor, with no
        # rank decisions made from other columns.
        d=[1,0]
        for j in range(k):
            a0,b0=map(int,x[j,j])
            assert a0 or b0
            d=[(d[0]*a0-d[1]*b0)%p,(d[0]*b0+d[1]*a0)%p]
            inv=pow((a0*a0+b0*b0)%p,-1,p)
            tr,ti=mul(x[j],(a0*inv%p,(-b0)*inv%p),p)
            for h in range(j+1,k):
                u,v=map(int,x[h,j])
                x[h,:,0]=(x[h,:,0]-u*tr+v*ti)%p
                x[h,:,1]=(x[h,:,1]-u*ti-v*tr)%p
        assert d==det and any(d)
        zero=[j for j in cols if not sum(cases[j][p][0]["all_nonzero_rows_by_PBW_degree_0_16"])]
        field_ranks.append({"prime":p,"sketch_rank":k,"pivot_columns":[cols[j] for j in columns],
                            "selected_buckets":rows,"minor_determinant":det,
                            "literal_zero_columns":zero,
                            "exact_modular_rank_on_covered_columns":k if k==len(cols)-len(zero) else None,
                            "per_column_residual_counts":{
                                j:sum(cases[j][p][0]["all_nonzero_rows_by_PBW_degree_0_16"]) for j in cols},
                            "rows_sha256":{j:cases[j][p][2] for j in cols}})
    result={"schema":"11d-literal-ordinary-null-Weyl-scalar-preserving-rank-v1",
            "columns":cols,"source_receipt_sha256":source_hash,"captured_count":len(cols),
            "source_schedule_sha256":digest(schedule_raw),"fields":field_ranks,
            "scope":"Direct Weyl necessary condition at pure p0. Characteristic-zero lower rank bounds come from nonzero projected minors; exact modular rank is reported only when literal zero columns furnish the upper bound. Not an ordinary Riemann+matter joint rank or a generic-momentum negative proof."}
    with a.output.open("x") as f:
        json.dump(result,f,indent=2,sort_keys=True)
        f.write("\n")
    print("covered",len(cols),"ranks",[q["sketch_rank"] for q in field_ranks])


if __name__=="__main__":
    main()
