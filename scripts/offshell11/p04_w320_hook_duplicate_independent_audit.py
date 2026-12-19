#!/usr/bin/env python3
"""Independent two-cross-cell and representation audit of W320 hook duplication."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H
from p04_new_fermion320_cross_slice import inclusion
from p04_new_fermion1408_hook429_probe_v2 import G


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031"


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    frozen=json.loads((BASE/"all11_gauge_solution.json").read_text())
    duplicate=json.loads((BASE/"new_fermion320_hook_duplicate_identity.json").read_text())
    gauge=json.loads((BASE/"new_fermion320_form11_to_hook_gauge.json").read_text())
    cross=json.loads((BASE/"new_fermion320_hook_cross_duplicate.json").read_text())
    assert all(x["passed"] for x in (duplicate,gauge,cross))
    assert duplicate["B5_constant_Hom_S32_to_hook429"]==0
    assert duplicate["B5_constant_Hom_W320_to_hook429"]==1
    assert duplicate["reference_charge_zero_X_hook_j_exact_zero_cells"]==19360
    assert gauge["all_source_return_charge_pairs"]==1024
    assert gauge["exact_gauge_response_rank_in_six_raw_orders"]==0

    # Directly reconstruct both frozen cross cells from six Y order words,
    # rather than use quotient row values as input.
    cases=[("form1",(1,),(1,0,1),Fraction(-729)),
           ("form2",(1,2),(1,2,10),Fraction(45))]
    values=[]
    for name,axes,target,expected in cases:
        coeff=[Fraction(x) for x in next(x for x in frozen["per_irrep"] if x["irrep"]==name)["coefficient_matrix"][0]]
        j=gate.INDEX[name].index(axes)
        parts=[]
        for q,c in enumerate(coeff):
            part=Fraction(0)
            for u in range(11):
                spin,sign=gate.y_word(name,j,gate.FORM_ORDERS[q],u)[0]
                part+=c*sign*H(*target,u,spin).get(0,0)
            parts.append(part)
        assert sum(parts)==expected
        values.append({"source_copy":name+"-X0","target_hook":list(target),
                       "old_cross":str(expected),"new_minus_P320Y_cross":str(-expected),
                       "six_order_parts":[str(x) for x in parts]})

    # Independent sample of the gamma-trace inclusion killed by hook X.
    for eps in (0,7,31):
        emb=inclusion([int(s==eps) for s in range(32)],G)
        for target in ((1,0,1),(1,2,10),(6,2,6)):
            assert sum(emb[v][s]*H(*target,v,s).get(0,0)
                       for v in range(11) for s in range(32))==0

    out=BASE/"new_fermion320_hook_duplicate_independent_audit.json"
    receipt={"schema":"p04-w320-hook-duplicate-independent-audit-v1","passed":True,
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (
                 BASE/"new_fermion320_hook_duplicate_identity.json",
                 BASE/"new_fermion320_form11_to_hook_gauge.json",
                 BASE/"new_fermion320_hook_cross_duplicate.json")},
             "direct_cross_cells":values,
             "X_hook_j_sampled_zero_cells":9,
             "full_X_hook_j_cells_primary_bound":19360,
             "full_form11_gauge_charge_pairs_primary_bound":1024,
             "scope":"For hook429 return, W320 is operator-span duplicate: X_hook P320=X_hook. Two direct frozen cross cells -729 and +45 can be canceled by -P320 Y_old. This does not prove a full auxiliary block basis change, complete gauge graph or off-shell closure."}
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(out,sha(out))


if __name__=="__main__":main()
