#!/usr/bin/env python3
"""Check whether the physical descendant image splits under null rotations."""

import argparse
import json
from pathlib import Path

import numpy as np

from check_primitive_curvature_quotient import block, forms, parity, quotient
from solve_descendant_prolongations import echelon
from verify_descendant_prolongation_certificate import sha


def rank(m):
    return len(echelon([{int(i):int(row[i]) for i in np.flatnonzero(row)} for row in m]))


def rotation(gamma,k,tag,axis):
    masks=[x for x in forms(k) if not x&1]
    where={x:i for i,x in enumerate(masks)}
    delta=[a[0][0] for a in gamma]
    shift=delta[1]^delta[axis]
    N=np.zeros((len(masks),len(masks)),np.int64)
    for j,m in enumerate(masks):
        s=tag^parity(m,delta)
        # On V/<p>, 2 N sends e1 to 2 e_axis and annihilates
        # the other basis vectors; the omitted term is proportional to p.
        if m&2 and not m>>axis&1:
            z=m^2^(1<<axis)
            assert s==(tag^shift)^parity(z,delta)
            N[where[z],j]+=2*(-1)**((m&((1<<axis)-1)&~3).bit_count())
        # The spin action for the doubled null rotation is Gamma_axis slash(p).
        for a in (0,1):
            mid,c=gamma[a][s]
            dest,d=gamma[axis][mid]
            assert dest==(tag^shift)^parity(m,delta)
            N[j,j]+=c*d
    return shift,N


def audit(data,axis):
    g=data["gamma_columns"]
    block_W=[]
    N3=[]
    N1=[]
    for tag in range(32):
        f,_,_,W=block(g,tag)
        block_W.append((quotient(f,1)@W)[:,1:]) # e0 has been removed on the input
        s,w=rotation(g,3,tag,axis)
        ss,v=rotation(g,1,tag,axis)
        assert s==ss
        N3.append(w)
        N1.append(v)
    stats=[]
    for tag in range(32):
        other=tag^s
        assert np.array_equal(N3[tag]@block_W[tag],block_W[other]@N1[tag])
        assert not (N3[tag]@N3[other]@N3[tag]).any()
        for exponent,out,M in ((1,other,N3[tag]),(2,tag,N3[other]@N3[tag])):
            r=rank(M)
            i=rank(M@block_W[tag])
            q=rank(np.c_[M,block_W[out]])-10
            assert r>=i+q
            stats.append({"xor_sector":tag,"power":exponent,
                          "rank_ambient":r,"rank_on_physical_band":i,
                          "rank_quotient":q,"nonadditivity":r-i-q})
    R={}
    for k in (1,2):
        entries=[e for e in stats if e["power"]==k]
        columns=("rank_ambient","rank_on_physical_band","rank_quotient","nonadditivity")
        R[k]={n:sum(q[n] for q in entries) for n in columns}
    return {
        "schema":"11d-primitive-descendant-null-rotation-splitting-v1",
        "rotation_transverse_axis":axis,
        "generator_intertwiner_checks":32*120*10,
        "ambient_and_subquotient_ranks":R,
        "one_generator_rules_out_equivariant_complement":any(r["nonadditivity"]>0 for r in R.values()),
        "sector_ranks":stats,
        "scope":"Splitting of the W^2 vector-spinor descendant image inside the target three-form quotient, under one element of the null little algebra."
    }


def joint_images(data):
    g=data["gamma_columns"]
    Ws=[(quotient(f,1)@W)[:,1:] for f,_,_,W in [block(g,k) for k in range(32)]]
    N={i:[rotation(g,3,k,i) for k in range(32)] for i in range(2,11)}
    tags={i:N[i][0][0] for i in N}
    for i,n in N.items():
        for k,(s,M) in enumerate(n):
            z,N1=rotation(g,1,k,i)
            assert z==s and np.array_equal(M@Ws[k],Ws[k^s]@N1)
    ans={}
    for mode,words in (
        ("two",[(2,),(3,)]),
        ("nine",[(i,) for i in range(2,11)]),
        ("all_quadratic",[(i,j) for i in range(2,11) for j in range(i,11)]),
    ):
        r0=r1=r2=0
        for tag in range(32):
            terms=[]
            band=[]
            for w in words:
                input_tag=tag
                for i in w:
                    input_tag^=tags[i]
                at=input_tag
                M=None
                for i in reversed(w):
                    assert N[i][at][0]==tags[i]
                    op=N[i][at][1]
                    M=op if M is None else op@M
                    at^=tags[i]
                assert at==tag
                # Keep only nonzero columns and remove duplicates, including
                # repeated products across the nine rotations.
                terms.append(M[:,np.any(M,axis=0)])
                v=M@Ws[input_tag]
                band.append(v[:,np.any(v,axis=0)])
            A=np.unique(np.c_[tuple(terms)],axis=1)
            I=np.unique(np.c_[tuple(band)],axis=1)
            r0+=rank(A)
            r1+=rank(I)
            r2+=rank(np.c_[A,Ws[tag]])-10
        assert r0>=r1+r2
        ans[mode]={"ambient":r0,"physical_band":r1,"quotient":r2,"nonadditivity":r0-r1-r2}
        print(mode,ans[mode],flush=True)
    return ans


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("clifford",type=Path)
    a.add_argument("output",type=Path)
    a.add_argument("--axis",type=int,default=2,choices=range(2,11))
    a.add_argument("--joint",action="store_true")
    p=a.parse_args()
    data=json.loads(p.clifford.read_bytes())
    out=audit(data,p.axis)
    if p.joint:
        out["joint_rotation_image_ranks"]=joint_images(data)
        out["all_nine_generator_intertwiner_cells"]=9*32*120*10
        out["null_little_group_equivariant_complement_exists"] = not any(
            v["nonadditivity"]>0 for v in out["joint_rotation_image_ranks"].values())
        # If all these necessary checks had passed, this would not prove
        # splitting. Here retain only the logically valid negative verdict.
        assert not out["null_little_group_equivariant_complement_exists"]
    out["input_sha256"]=sha(p.clifford)
    p.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k!="sector_ranks"}))
