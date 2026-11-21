#!/usr/bin/env python3
"""Original Hodge/R·J forward canary for k8/84n correction on selected j8."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_theta12_k7_84_pair_forward_selected_canary_v1 as forward
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as selected
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_k8_84n_forward_selected_j8_canary_v1.json"
HIGHEST=BASE/"theta12_source_highest_fast_k4_84.json"
PAIR=BASE/"theta11_pair_j3_16.json"
COPY=0


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value) if isinstance(value,list) else Fraction(value)


def main():
    assert not OUT.exists()
    highest=json.loads(HIGHEST.read_text())
    pair=json.loads(PAIR.read_text())
    assert highest["passed"] and pair["passed"]
    spinor,inverse_spinor=old.source_maps()
    pivot=pair["exterior_pivot_rows"][0]
    radical=tuple(pivot["active"])
    active=tuple(pivot["radical"])
    mask,phase=batch.pair.mapped_mask(radical,active,spinor)
    target={"physical_mask":mask,"physical_phase":list(phase),"target_type":"16",
            "w_covectors":((0,1),(2,-1)),"radical":list(radical),"active":list(active)}
    assert mask.bit_count()==11 and (mask&65535).bit_count()==8
    _,action=batch.probe.actions()
    physical_query=forward.target_query(target,action,json.loads(batch.W.read_text()))
    correction=[[[active,radical,q(coefficient)]
                 for radical,active,coefficient in highest["basis"][COPY]]]
    assert len(correction[0])==len(highest["basis"][COPY])
    summary,rows=batch.lowering.transport("84",[
        {"radical_degree":8,"copy":COPY,"seed":correction[0]}])
    forms=forward.paired_forms("84n")
    phase_map=json.loads(batch.PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g,c,h=batch.scalar.frame()
    spinor_physical=batch.image.spinor_maps(g,c,phase_map,batch.cd.charge_dual())
    value=[Fraction(0),Fraction(0)]
    hits=records=0
    first=None
    for ext_index,copyrows in enumerate(rows):
        for radical,active,numerator,denominator in copyrows[0]:
            records+=1
            source_mask,phase_pair=batch.pair.mapped_mask(radical,active,spinor_physical)
            by_form=physical_query.get(source_mask)
            if not by_form:
                continue
            for form,er,ei in forms[ext_index]:
                weight=by_form.get(form)
                if weight is None:
                    continue
                re,im=batch.multiply(phase_pair,(er,ei))
                re,im=batch.multiply((re,im),weight)
                delta=(Fraction(numerator*re,denominator),Fraction(numerator*im,denominator))
                value[0]+=delta[0];value[1]+=delta[1]
                hits+=1
                if first is None and any(delta):
                    first={"external_index":ext_index,"source_record":[radical,active,numerator,denominator],
                           "physical_source_mask":source_mask,"external_form":form,
                           "one_record_doubling_delta":[str(x) for x in delta]}
    assert records==summary["support_by_copy"][0]
    preadjoint=selected.query([target],"84","84n","d0",8,action,
                               spinor,inverse_spinor,{})
    predicted=old.evaluate(preadjoint,"84",correction,1)[0][0]
    assert value==predicted and any(value)
    assert first is not None
    report={"schema":"direct-theta12-k8-84n-forward-selected-j8-canary-v1",
            "passed":True,"source_correction_copy":COPY,
            "source_highest_terms":len(correction[0]),
            "physical_transport_records":records,"selected_target":target,
            "physical_query_masks":len(physical_query),"action_hits":hits,
            "direct_forward_response":[[x.numerator,x.denominator] for x in value],
            "preadjoint_response":[[x.numerator,x.denominator] for x in predicted],
            "positive_one_record_mutation":first,
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in
                            (HIGHEST,PAIR,batch.W,batch.PHASE,batch.probe.ACTIONS)},
            "scope":"One original highest-to-physical Hodge/R·J correction copy and one selected j8 W16 copy0-minus-copy2 target. Direct forward and preadjoint actions agree exactly; doubling one nonzero physical source record gives a positive mutation. This is only a source/action ABI canary, not a complete j8 or first-lift claim."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
