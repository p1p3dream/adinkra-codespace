#!/usr/bin/env python3
"""Original-forward first-cell check of the fixed j6 backspill."""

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
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old

BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_j6_fixed2_backspill_independent_v1.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(name):
    return json.loads((BASE/name).read_text())


def rat(x):
    return Fraction(*x) if isinstance(x,list) else Fraction(x)


def combined(basis,weights,swap=False):
    result=defaultdict(Fraction)
    for copy,weight in weights.items():
        for radical,active,coefficient in basis[copy]:
            if swap:
                radical,active=active,radical
            result[tuple(radical),tuple(active)]+=weight*rat(coefficient)
    return [[list(r),list(a),value] for (r,a),value in sorted(result.items()) if value]


def physical_query(target,mode,action,w,paction):
    answer=defaultdict(lambda:defaultdict(lambda:[0,0]))
    tmask=target["physical_mask"]
    for copy,sign in target["w_covectors"]:
        for flat,wr,wi in w["highest_covectors"][target["target_type"]]["covector_rows"][copy]:
            a,alpha=divmod(flat,32)
            if mode=="d0":
                candidates=((beta,beta,1,tmask|(1<<beta)) for beta in range(32)
                            if not tmask>>beta&1)
            else:
                candidates=((rho,beta,psign,tmask^(1<<rho))
                            for rho,(beta,psign) in paction.items() if tmask>>rho&1)
            for slot,beta,psign,source_mask in candidates:
                orientation=-1 if (source_mask&((1<<slot)-1)).bit_count()&1 else 1
                for form,ar,ai in action[a,alpha,beta]:
                    value=answer[source_mask][form]
                    value[0]+=sign*orientation*psign*(wr*ar-wi*ai)
                    value[1]+=sign*orientation*psign*(wr*ai+wi*ar)
    return {mask:{form:tuple(pair) for form,pair in forms.items() if any(pair)}
            for mask,forms in answer.items() if any(any(pair) for pair in forms.values())}


def paired_forms(typ,branch):
    degree={"36":2,"84":3,"126":4}[typ]
    exts=list(itertools.combinations(range(9),degree))
    index={ext:i for i,ext in enumerate(exts)}
    result=[None]*len(exts)
    for ext in exts:
        paired,metric=batch.image.inverse_form_metric(ext)
        assert result[index[paired]] is None
        result[index[paired]]=[(batch.FORMS[form],*batch.image.gaussian(metric*coefficient))
                               for form,coefficient in batch.image.vector_transport(ext,branch).items()]
    assert all(item is not None for item in result)
    return result


def forward_cell(seed,typ,branch,degree,mode,target,spinor,action,w,paction):
    summary,transport=batch.lowering.transport(typ,[{"radical_degree":degree,"copy":0,"seed":seed}])
    forms=paired_forms(typ,branch)
    query=physical_query(target,mode,action,w,paction)
    total=[Fraction(0),Fraction(0)]
    hits=0
    first=None
    records=0
    for ext_index,copyrows in enumerate(transport):
        for radical,active,numerator,denominator in copyrows[0]:
            records+=1
            mask,phase=batch.pair.mapped_mask(radical,active,spinor)
            by_form=query.get(mask)
            if not by_form:
                continue
            for form,er,ei in forms[ext_index]:
                row=by_form.get(form)
                if row is None:
                    continue
                re,im=batch.multiply(phase,(er,ei))
                re,im=batch.multiply((re,im),row)
                contribution=[Fraction(numerator*re,denominator),
                              Fraction(numerator*im,denominator)]
                total=[x+y for x,y in zip(total,contribution)]
                hits+=1
                if first is None and any(contribution):
                    first={"external_index":ext_index,"source_mask":mask,
                           "form":form,"source_record":[radical,active,numerator,denominator],
                           "one_record_doubling_delta":[str(x) for x in contribution]}
    assert records==summary["support_by_copy"][0]
    return total,records,hits,first


def main():
    assert not OUT.exists()
    producer_path=BASE/"theta12_j6_fixed2_backspill_v1.json"
    producer=load(producer_path.name)
    assert digest(producer_path)=="204cb01e6cd2a217034b41c24fa967c9ec3e76f4347d0475607f96d81fb1deec"
    assert producer["passed"] and producer["nonzero_counts"]==[92,93]
    for relative,expected in producer["bindings"].items():
        assert digest(ROOT/relative)==expected
    relation=load("theta10_j0123_lift_relation_basis.json")
    solutions=load("theta12_j7_j8_fixed2_exact_backsolve_v1.json")
    labels=[tuple(x) for x in relation["source_labels"]]
    source_weights=[]
    for free in (37,38):
        weights=defaultdict(Fraction)
        for index,relative in relation["fifty_joint_relations"][free]:
            if index<249:
                continue
            for source_index,coefficient in relation["p0_kernel_vectors"][index-249]:
                degree,typ,branch,copy=labels[source_index]
                if degree==6:
                    assert (typ,branch)==("84","84p")
                    weights[copy]+=rat(relative)*rat(coefficient)
        source_weights.append(weights)
    correction_weights=[]
    for sparse in solutions["solution_sparse_rows"]:
        assert all(not 89<=index<121 for index,_ in sparse)
        correction_weights.append({
            "36":{index:rat(value) for index,value in sparse if index<34},
            "126":{index-34:rat(value) for index,value in sparse if 34<=index<89}})
    spinor,_=old.source_maps()
    pair=load("theta11_pair_j5_16.json")
    pivot=pair["exterior_pivot_rows"][0]
    radical=tuple(pivot["active"]);active=tuple(pivot["radical"])
    mask,phase=batch.pair.mapped_mask(radical,active,spinor)
    target={"physical_mask":mask,"target_type":"16","w_covectors":((0,1),),
            "physical_phase":phase,"radical":radical,"active":active}
    assert mask.bit_count()==11 and (mask&65535).bit_count()==6
    w=json.loads(batch.W.read_text())
    _,action=batch.probe.actions()
    pre=load("theta12_lift_preflight.json")
    paction={rho:(beta,sign) for beta,rho,sign in pre["momentum_active_spinor_entries"]}
    parts=[]
    for typ,branch,mode,degree,name,weights,swap in (
        ("84","84p","momentum",6,"theta10_source_highest_k6_84.json",source_weights[0],False),
        ("36","36","d0",7,"theta12_source_highest_fast_k5_36.json",correction_weights[0]["36"],True),
        ("126","126","d0",7,"theta12_source_highest_fast_k5_126.json",correction_weights[0]["126"],True)):
        seed=combined(load(name)["basis"],weights,swap)
        assert len(seed)==producer["combined_highest_support"][f"{mode}/{degree}/{branch}"][0]
        response,records,hits,first=forward_cell(seed,typ,branch,degree,mode,target,spinor,action,w,paction)
        parts.append({"mode":mode,"degree":degree,"branch":branch,"response":[str(x) for x in response],
                      "highest_terms":len(seed),"physical_records":records,"action_hits":hits,
                      "first_nonzero_record":first})
    total=[sum(Fraction(part["response"][axis]) for part in parts) for axis in range(2)]
    expected=Fraction(*producer["nonzero_residuals"][0][0][1])
    assert total==[expected,Fraction(0)] and expected!=0
    assert any(part["first_nonzero_record"] is not None for part in parts)
    report={"schema":"direct-theta12-j6-fixed2-backspill-independent-v1","passed":True,
            "producer_sha256":digest(producer_path),"first_target":target,
            "free_label":37,"parts":parts,"total_response":[str(x) for x in total],
            "expected_real":[expected.numerator,expected.denominator],
            "source_and_correction_normalization_checked":True,
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in
                            (producer_path,BASE/"theta10_j0123_lift_relation_basis.json",
                             BASE/"theta12_j7_j8_fixed2_exact_backsolve_v1.json",
                             BASE/"theta10_source_highest_k6_84.json",
                             BASE/"theta12_source_highest_fast_k5_36.json",
                             BASE/"theta12_source_highest_fast_k5_126.json",
                             BASE/"theta11_pair_j5_16.json",batch.W,batch.PHASE,batch.probe.ACTIONS)},
            "scope":"Original-forward first nonzero j6 physical target cell for displayed fixed free37 correction. This falsifies only this correction choice, not alternative corrections or source combinations."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
