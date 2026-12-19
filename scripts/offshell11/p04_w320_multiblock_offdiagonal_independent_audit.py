#!/usr/bin/env python3
"""Independent exact offdiagonal hook-coordinate replay for displayed P04 fit."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031"


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    frozen=json.loads((BASE/"all11_gauge_solution.json").read_text())
    primary=BASE/"new_fermion320_multiblock_offdiagonal_holdout.json"
    receipt=json.loads(primary.read_text())
    assert receipt["passed"]
    coeff=[Fraction(x) for x in next(x for x in frozen["per_irrep"] if x["irrep"]=="form1")["coefficient_matrix"][0]]
    assert gate.INDEX["form1"][1]==(1,)
    target=(1,0,1)
    order=[]
    for q,word in enumerate(gate.FORM_ORDERS):
        raw=0
        for u in range(11):
            spin,sign=gate.y_word("form1",1,word,u)[0]
            raw+=sign*H(*target,u,spin).get(0,0)
        order.append(coeff[q]*raw)
    assert [str(x) for x in order]==receipt["old_X0Y0_return_order_contributions"]
    assert sum(order)==Fraction(-729)
    assert all(not H(*target,0,eps) for eps in range(32))
    # The displayed W320 hook source uses hook2-X0, form3-X0 and form1-X1,
    # never the form1-X0 source. The three form W320 copies return only to
    # their own form target; the W1408 M path receives hook sources only.
    hook=json.loads((BASE/"new_fermion320_gamma2_hook_repair.json").read_text())
    raw=hook["W320_raw_16_source_coefficients"]
    channels=json.loads((BASE/"new_fermion320_gamma2_composite_gauge.json").read_text())["source_channel_order"]
    assert len(raw)==len(channels)==16
    assert all(name!="form1" or kind==1 for (name,kind,_),x in zip(channels,raw) if Fraction(x))
    assert receipt["displayed_new_path_cross_coefficient"].startswith("0 by")
    assert receipt["translation_cross_coefficient"].startswith("0 because")
    out=BASE/"new_fermion320_multiblock_offdiagonal_independent_audit.json"
    result={"schema":"p04-w320-multiblock-offdiagonal-independent-audit-v1","passed":True,
            "input_sha256":{str(primary.relative_to(ROOT)):sha(primary)},
            "old_return_order_contributions":[str(x) for x in order],
            "old_X0Y0_cross_coefficient":"-729",
            "gauge_rows_on_target_zero":32,
            "scope":"One exact form11-X0 to hook429 offdiagonal quotient cell rejects only the displayed separate-copy multiblock fit at charge pair00. Coupled copy maps, other affine choices, gauge presentations and full off-shell closure remain open."}
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(out,sha(out))


if __name__=="__main__":main()
