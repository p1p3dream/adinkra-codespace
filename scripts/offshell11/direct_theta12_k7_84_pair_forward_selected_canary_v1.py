#!/usr/bin/env python3
"""Original-forward k7/84 physical canary on selected j6 invariant row zero."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import itertools
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import q

BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_k7_84_pair_forward_selected_canary_v1.json"
HIGHEST=BASE/"theta12_source_highest_fast_k5_84.json"
SECTOR=BASE/"theta12_j6_full89_correction_84n_copy00_08_v1.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def target_query(target,action,w):
    output=defaultdict(lambda:defaultdict(lambda:[0,0]))
    mask=target["physical_mask"]
    for copy,sign in target["w_covectors"]:
        for flat,wr,wi in w["highest_covectors"][target["target_type"]]["covector_rows"][copy]:
            a,alpha=divmod(flat,32)
            for beta in range(32):
                if mask>>beta&1:
                    continue
                source_mask=mask|(1<<beta)
                orientation=-1 if (source_mask&((1<<beta)-1)).bit_count()&1 else 1
                for form,ar,ai in action[a,alpha,beta]:
                    re=sign*orientation*(wr*ar-wi*ai)
                    im=sign*orientation*(wr*ai+wi*ar)
                    output[source_mask][form][0]+=re
                    output[source_mask][form][1]+=im
    return {mask:{form:tuple(value) for form,value in forms.items() if any(value)}
            for mask,forms in output.items() if any(any(value) for value in forms.values())}


def paired_forms(branch):
    exts=list(itertools.combinations(range(9),3))
    ext_index={ext:i for i,ext in enumerate(exts)}
    result=[None]*len(exts)
    for ext in exts:
        paired,metric=batch.image.inverse_form_metric(ext)
        position=ext_index[paired]
        assert result[position] is None
        result[position]=[(batch.FORMS[form],*batch.image.gaussian(metric*coefficient))
                          for form,coefficient in batch.image.vector_transport(ext,branch).items()]
    assert all(value is not None for value in result)
    return result


def main():
    assert not OUT.exists()
    highest=json.loads(HIGHEST.read_text())
    sector=json.loads(SECTOR.read_text())
    assert highest["passed"] and sector["passed"]
    seed=[[active,radical,-(q(coefficient) if isinstance(coefficient,list) else int(coefficient))]
          for radical,active,coefficient in highest["basis"][0]]
    assert len(seed)==sector["basis_supports"][0]
    summary,rows=batch.lowering.transport("84",[
        {"radical_degree":7,"copy":0,"seed":seed}])
    assert len(rows)==84
    target=sector["target_rows"][0]
    assert target["target_type"]=="16" and target["w_covectors"]==[[1,1],[3,-1]]
    w=json.loads(batch.W.read_text())
    _,action=batch.probe.actions()
    query=target_query(target,action,w)
    phase=json.loads(batch.PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g,c,h=batch.scalar.frame()
    spinor=batch.image.spinor_maps(g,c,phase,batch.cd.charge_dual())
    forms={branch:paired_forms(branch) for branch in ("84p","84n")}
    totals={branch:[Fraction(0),Fraction(0)] for branch in forms}
    records=0
    hits={branch:0 for branch in forms}
    first_delta=None
    for ext_index,copyrows in enumerate(rows):
        for radical,active,numerator,denominator in copyrows[0]:
            records+=1
            mask,phase_pair=batch.pair.mapped_mask(radical,active,spinor)
            by_form=query.get(mask)
            if not by_form:
                continue
            for branch in forms:
                for form,er,ei in forms[branch][ext_index]:
                    weight=by_form.get(form)
                    if weight is None:
                        continue
                    re,im=batch.multiply(phase_pair,(er,ei))
                    re,im=batch.multiply((re,im),weight)
                    value=(Fraction(numerator*re,denominator),
                           Fraction(numerator*im,denominator))
                    totals[branch][0]+=value[0]
                    totals[branch][1]+=value[1]
                    hits[branch]+=1
                    if branch=="84n" and first_delta is None and any(value):
                        first_delta={"external_index":ext_index,"source_record":[radical,active,numerator,denominator],
                                     "physical_source_mask":mask,"external_form":form,
                                     "one_record_doubling_delta":[str(x) for x in value]}
    expected=[q(value) for value in sector["responses"][0][0]]
    assert totals["84n"]==expected==[Fraction(7392),Fraction(0)]
    assert totals["84p"]==[0,0]
    assert first_delta is not None and any(Fraction(x) for x in first_delta["one_record_doubling_delta"])
    assert records==summary["support_by_copy"][0]
    report={"schema":"direct-theta12-k7-84-paired-forward-selected-canary-v1",
            "passed":True,"target_row":target,"source_highest_copy":0,
            "source_highest_terms":len(seed),"physical_transport_records":records,
            "selected_physical_query_masks":len(query),
            "responses":{branch:[[x.numerator,x.denominator] for x in value]
                         for branch,value in totals.items()},
            "action_hits":hits,"positive_one_record_mutation":first_delta,
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in
                            (HIGHEST,SECTOR,batch.W,batch.PHASE,batch.probe.ACTIONS)},
            "scope":"Original highest-to-physical Hodge/R·J transport and forward selected j6 row0 action for paired external 84 branches. The source copy0 84n response is +7392; 84p is zero on this row. Mutation doubles one nonzero physical source record, not a highest vector, and is an ABI control only. Other selected rows and complete target sectors are outside this canary."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
