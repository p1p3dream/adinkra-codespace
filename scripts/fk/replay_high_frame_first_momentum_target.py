#!/usr/bin/env python3
"""Explicit first-order PBW target lift from the normalized null Clifford module."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from solve_descendant_reduced_null_module import FIBRES, derivative, dot, mul, psi_embedding, terms
from verify_descendant_reduced_null_physical import accum, build_metric_rows, build_reverse

S=32
TOP=(1<<S)-1
ONE=(1,0)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def left_d(fields, a):
    out=defaultdict(dict)
    bit=1<<a
    for (order,mask),row in fields.items():
        repeats=bool(mask&bit)
        effective=order+int(repeats)
        if effective>1 or (repeats and a>=16):
            continue
        s=(-1)**((mask&(bit-1)).bit_count())
        z=out[effective,mask^bit]
        for key,val in row.items():
            accum(z,key,val,s)
    return {k:v for k,v in out.items() if v}


def apply_dense_rows(rows, fields):
    out={}
    for key,col in fields.items():
        row={i: v for i,r in enumerate(rows) if any(v:=dot(r,col))}
        if row:
            out[key]=row
    return out


def apply_reverse(hrows, arows, metric, form):
    out=defaultdict(dict)
    for rows,fields in ((hrows,metric),(arows,form)):
        for (order,mask),col in fields.items():
            if order:
                continue
            z=out[1,mask]
            for (r,c),scalar in rows.items():
                if c in col:
                    accum(z,r,col[c],scalar)
    return {k:v for k,v in out.items() if v}


def coinduce(state, field, odd):
    out={}
    for size in range(4):
        if bool((1+size)%2) != odd:
            continue
        for word in combinations(range(16),size):
            c=ONE
            m=state
            order=0
            for d in word:
                order+=int(m.bit_count()%2 == 0)
                m, phase=derivative(d,m)
                c=mul(c,phase)
            assert order<=1
            mask=TOP^sum(1<<d for d in word)
            sign=(-1)**sum((mask&((1<<d)-1)).bit_count() for d in word)
            if field[m]:
                out[order,mask]={i:mul(c,v) if sign==1 else mul((-c[0],-c[1]),v)
                                 for i,v in field[m].items()}
    return out


def logical_cells(fields, width):
    return len(fields)*width


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("output",type=Path)
    arg=p.parse_args()
    r=arg.root
    d=r/"physical-fk-unchanged-descendant-prolongation-20261119"
    c=r/"physical-fk-pure-primitive-source-20261119"
    paths=dict(n=d/"prolongation-null-fixture.json",
        cl=c/"null-clifford-section-complete-fixture.json",
        ex=d/"null-rational-maps-and-minors.json",
        seed=d/"reduced-null-minimal-module.json",
        check=d/"reduced-null-physical-module-verification-v2.json")
    h={k:digest(v) for k,v in paths.items()}
    f={k:json.loads(v.read_bytes()) for k,v in paths.items()}
    n,cl,ex,seed=(f[k] for k in ("n","cl","ex","seed"))
    assert seed["input_sha256"]=={paths[k].name:h[k] for k in ("n","cl","ex")}
    assert f["check"]["physical_ranks_h_A_psi_and_joint_boson"]==[44,84,128,128]
    labels,forms,amat,_=terms(n,cl,ex)
    _,vt=psi_embedding(n,ex)
    v=[{} for _ in range(FIBRES)]
    for m,k,a,b,c,d in seed["exact_solutions"][0]["psi_seeds"]:
        v[m][k]=(Q(a,b),Q(c,d))
    vp=[{i:z for i,row in enumerate(vt) if any(z:=dot(row,col))} for col in v]
    pairs=list(combinations_with_replacement(range(2,11),2))
    hmat=build_metric_rows(cl,vt,pairs)
    grav,flux=build_reverse(cl["gamma_columns"],forms,pairs)
    hfields=[{i:z for i,row in enumerate(hmat[0]) if any(z:=dot(row,v[m^1]))}
             for m in range(FIBRES)]
    afields=[{i:z for i,row in enumerate(amat[0]) if any(z:=dot(row,v[m^1]))}
             for m in range(FIBRES)]
    # All 128 fermionic states have verified full rank. Four distinct states
    # replay the complete PBW coefficient multiplication used in the proof.
    states=[1,7,73,254]
    assert all(m.bit_count()%2==1 and v[m] for m in states)
    cells=dict(metric=0,threeform=0,reverse=0)
    supports=[]
    for m in states:
        vv=coinduce(m,v,True)
        ps=coinduce(m,vp,True)
        hh=coinduce(m,hfields,False)
        aa=coinduce(m,afields,False)
        assert ps[0,TOP]==vp[m]
        assert all(set(i//S+1 for i in z)<=set(range(2,11)) for z in ps.values())
        assert {(k,x.bit_count()) for k,x in ps}=={(0,32),(1,30)}
        assert {(k,x.bit_count()) for k,x in hh}=={(0,31),(1,29)}
        assert {(k,x.bit_count()) for k,x in aa}=={(0,31),(1,29)}
        for d in range(S):
            dh=left_d(hh,d);rh=apply_dense_rows(hmat[d],vv)
            assert dh==rh,(m,d,"metric")
            da=left_d(aa,d);ra=apply_dense_rows(amat[d],vv)
            assert da==ra,(m,d,"threeform")
            dp=left_d(ps,d);rp=apply_reverse(grav[d],flux[d],hh,aa)
            assert dp==rp,(m,d,"reverse")
            cells["metric"]+=logical_cells(dh,45)
            cells["threeform"]+=logical_cells(da,120)
            cells["reverse"]+=logical_cells(dp,320)
        supports.append(dict(state=m,h=len(hh),A3=len(aa),psi=len(ps)))
    out=dict(schema="11d-normalized-first-momentum-target-rees-v1",
        input_sha256=h,verified_states=states,coinduced_supports=supports,
        logical_coefficient_cells_on_nonempty_PBW_slots=cells,
        target_top_physical_fermion_dimensions=128,
        normalized_bracket="d_a^2=t on sixteen active charges; all other raw anticommutators zero",
        scope=("Literal PBW representation of the three radiation-gauge target equations on "
               "p=t(e^0+e^1), t^2=0. Spacetime longitudinal repair uses actual gradients; "
               "the degree-one frozen source correction is not asserted."))
    arg.output.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print("Exact normalized target lift on the first null momentum band:",cells)


if __name__=="__main__":
    main()
