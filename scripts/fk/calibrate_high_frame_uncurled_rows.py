#!/usr/bin/env python3
"""Test full first-order uncurled compilers against independent null PBW targets."""
import argparse
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json
from pathlib import Path
from compile_high_frame_first_momentum_head import add, metric_rule, quotient_metric, quotient_spinor, spinor_rule
from replay_high_frame_first_momentum_target import coinduce
from solve_descendant_reduced_null_module import FIBRES, dot, psi_embedding, terms
from verify_descendant_reduced_null_physical import build_metric_rows

ALL=(1<<32)-1


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("output",type=Path)
    args=p.parse_args()
    d=args.root/"physical-fk-unchanged-descendant-prolongation-20261119"
    c=args.root/"physical-fk-pure-primitive-source-20261119"
    files=(d/"prolongation-null-fixture.json",c/"null-clifford-section-complete-fixture.json",
           d/"null-rational-maps-and-minors.json",d/"reduced-null-minimal-module.json")
    n,cl,ex,seed=(json.loads(f.read_bytes()) for f in files)
    _,forms,amat,_=terms(n,cl,ex)
    _,vt=psi_embedding(n,ex)
    v=[{} for _ in range(FIBRES)]
    for m,k,rr,rd,ir,xd in seed["exact_solutions"][0]["psi_seeds"]:
        v[m][k]=(Q(rr,rd),Q(ir,xd))
    vp=[{i:z for i,row in enumerate(vt) if any(z:=dot(row,col))} for col in v]
    pairs=list(combinations_with_replacement(range(2,11),2))
    hmat=build_metric_rows(cl,vt,pairs)
    hh=[{i:z for i,row in enumerate(hmat[0]) if any(z:=dot(row,v[m^1]))} for m in range(FIBRES)]
    aa=[{i:z for i,row in enumerate(amat[0]) if any(z:=dot(row,v[m^1]))} for m in range(FIBRES)]
    def descending(fields,coords,j):
        return { (t,w,*coords(i)):sg*z[j]
                for (t,w),row in fields.items()
                for sg in ((-1)**(w.bit_count()*(w.bit_count()-1)//2),)
                for i,z in row.items() if z[j]}
    cases=[]
    for state in (1,7):
        raw_h=coinduce(state,hh,False)
        raw_a=coinduce(state,aa,False)
        raw_v=coinduce(state,vp,True)
        for j in range(2):
            h=descending(raw_h,lambda i:pairs[i],j)
            ar=descending(raw_a,lambda i:(forms[i],),j)
            psi=descending(raw_v,lambda i:(i//32+1,i%32),j)
            initial=metric_rule(h,psi,cl)
            full_repair={}
            for (t,w,d,a,b),z in initial.items():
                if t:
                    continue
                assert w==ALL and a in (0,1) and b>=2
                sg=(-1)**((ALL>>(d+1)).bit_count())
                add(full_repair,(0,ALL^(1<<d),a,b),-sg*z)
            assert all(full_repair.get((0,w,1-a,b))==z for (t,w,a,b),z in full_repair.items())
            for k,v0 in full_repair.items():
                add(h,k,v0)
            f=metric_rule(h,psi,cl)
            rev=spinor_rule(h,ar,psi,cl)
            assert all(k[0]==1 for k in f.keys()|rev.keys())
            assert not quotient_metric(f)
            assert not quotient_spinor(rev),(state,j,len(quotient_spinor(rev)))
            cases.append(dict(state=state,phase=j,metric_longitudinal_repair_entries=len(full_repair),
                              forward_rows_in_actual_gauge=len(f),reverse_rows_in_actual_gauge=len(rev)))
    args.output.write_text(json.dumps(dict(schema="11d-full-uncurled-first-order-calibration-v1",
        exact_quotient_residual_zero=True,cases=cases,
        scope="Independent target calibration of first-order Ward conventions, not a frozen source lift."),indent=2,sort_keys=True)+"\n")
    print("Full normalized uncurled compiler agrees exactly with independent PBW targets.")


if __name__=="__main__":
    main()
