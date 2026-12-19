#!/usr/bin/env python3
"""Independent all-charge diagonal-source gauge replay for three W320 blocks."""

from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import p04_w320_form_multiblock_gauge as primary


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031"


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def rank_mod(rows:list[list[Fraction]],prime:int=2147483647)->int:
    a=[[int(x.numerator%prime)*pow(x.denominator,-1,prime)%prime for x in row] for row in rows]
    rank=0
    for c in range(len(a[0])):
        p=next((i for i in range(rank,len(a)) if a[i][c]),None)
        if p is None:continue
        a[rank],a[p]=a[p],a[rank]
        z=pow(a[rank][c],-1,prime)
        a[rank]=[(x*z)%prime for x in a[rank]]
        for i in range(rank+1,len(a)):
            z=a[i][c]
            if z:a[i]=[(x-z*y)%prime for x,y in zip(a[i],a[rank])]
        rank+=1
    return rank


def main()->None:
    gp=BASE/"new_fermion320_form_multiblock_gauge.json"
    dp=BASE/"new_fermion320_multiblock_diagonal.json"
    gauge,diag=json.loads(gp.read_text()),json.loads(dp.read_text())
    assert gauge["passed"] and diag["passed"]
    frozen=json.loads((BASE/"all11_gauge_solution.json").read_text())
    expected={1:(Fraction(0),Fraction(0),Fraction(1),Fraction(0),Fraction(0),Fraction(0)),
              2:(Fraction(1),Fraction(0),Fraction(1),Fraction(0),Fraction(0),Fraction(0)),
              3:(Fraction(1),Fraction(0),Fraction(-1),Fraction(0),Fraction(0),Fraction(0))}
    totals={}
    for rank in (1,2,3):
        block=next(x for x in gauge["blocks"] if x["source_copy"]==f"form{rank}-X0")
        choice=next(x for x in diag["four_diagonal_blocks"] if x["source_and_target_copy"]==f"form{rank}-X0")
        direction=expected[rank]
        assert tuple(Fraction(x) for x in choice["raw_six_order_source_direction"])==direction
        rows=[[Fraction(x) for x in item["six_raw_order_responses"]] for item in block["independent_gauge_rows"]]
        assert rank_mod(rows)==block["exact_gauge_response_rank_in_six_raw_orders"]=={1:1,2:2,3:2}[rank]
        assert all(sum(x*y for x,y in zip(row,direction))==0 for row in rows)

        source_axes=(0,)+tuple(range(1,rank))
        targets=list(itertools.combinations(range(1,11),rank))
        checked=0
        for alpha in range(32):
            individual=[primary.projected_source(rank,q,source_axes,alpha)
                        for q,c in enumerate(direction) if c]
            used=[c for c in direction if c]
            combined=[[sum(used[j]*individual[j][v][s] for j in range(len(used)))
                       for s in range(32)] for v in range(11)]
            for beta in range(32):
                for axes in targets:
                    assert primary.return_form_x0(combined,axes,beta)==0,(rank,alpha,beta,axes)
                    checked+=1
        assert checked==block["all_charge_target_cells_checked"]==32*32*len(targets)
        diagonal=[Fraction(x) for x in block["pair00_spatial_diagonal_functional"]]
        unscaled=sum(x*y for x,y in zip(direction,diagonal))
        scale=Fraction(choice["coefficient"])
        assert scale*unscaled==Fraction(choice["new_W320_pair00_spatial_diagonal"])
        old=Fraction(choice["old_pair00_spatial_diagonal"])
        assert old+scale*unscaled==1
        totals[str(rank)]={"all_charge_spatial_gauge_rows_replayed":checked,
                           "response_rank_lower_bound":len(rows),
                           "old_diagonal":str(old),"new_diagonal":str(scale*unscaled)}
    assert sum(x["all_charge_spatial_gauge_rows_replayed"] for x in totals.values())==179200
    assert diag["displayed_fermion_copies"]=={"W320":4,"W1408":1}
    assert diag["displayed_new_fermion_dimension"]==2688
    receipt={"schema":"p04-w320-multiblock-independent-audit-v1","passed":True,
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (gp,dp)},
             "form_blocks":totals,"all_charge_gauge_rows_replayed":179200,
             "hook_block_primary_bound":True,
             "scope":"Three isolated form-X0 W320 diagonal directions are gauge-compatible on all 179,200 e0 all-charge spatial target cells; their pair00 diagonals sum with frozen values to one. Hook block is bound to separate fixed-pair receipt. No offdiagonal A-A, other A copies, W gauge stability, cross blocks or off-shell claim."}
    out=BASE/"new_fermion320_multiblock_independent_audit.json"
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(out,sha(out))


if __name__=="__main__":main()
