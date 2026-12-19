#!/usr/bin/env python3
"""Independently audit selected k7 preadjoint support and a W-sign mutation."""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as selected
import direct_splitting_fourform330_d1_320_theta12_j7_j5scalar_copy_response_12p as j7
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as source
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_j6_j7_k7_84p_support_independent_v1.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def plus(rows,key,re,im):
    old=rows.get(key,(0,0))
    value=(old[0]+re,old[1]+im)
    if value==(0,0):
        rows.pop(key,None)
    else:
        rows[key]=value


def query(targets,branch,action,spinor,inverse_spinor,ext_type="84",source_degree=7):
    """Fresh two-stage physical action and paired-Hodge pullback."""
    forms=source.form_adapter(ext_type,branch)
    covectors=json.loads(batch.W.read_text())["highest_covectors"]
    physical=defaultdict(dict)
    for rowid,target in enumerate(targets):
        mask=target["physical_mask"]
        for copy,sign in target["w_covectors"]:
            for flat,wr,wi in covectors[target["target_type"]]["covector_rows"][copy]:
                a,alpha=divmod(flat,32)
                for beta in range(32):
                    if mask>>beta&1:
                        continue
                    source_mask=mask|(1<<beta)
                    orientation=-1 if (source_mask&((1<<beta)-1)).bit_count()&1 else 1
                    for form,ar,ai in action[a,alpha,beta]:
                        re=sign*orientation*(wr*ar-wi*ai)
                        im=sign*orientation*(wr*ai+wi*ar)
                        if re or im:
                            plus(physical[source_mask,form],rowid,re,im)
    pulled=defaultdict(lambda:defaultdict(dict))
    for (mask,form),rows in physical.items():
        if not rows:
            continue
        radical=tuple(sorted(inverse_spinor[i][1] for i in range(32)
                             if mask>>i&1 and inverse_spinor[i][0]==0))
        active=tuple(sorted(inverse_spinor[i][1] for i in range(32)
                            if mask>>i&1 and inverse_spinor[i][0]==1))
        if len(radical)!=source_degree:
            continue
        assert len(active)==12-source_degree
        check,phase=batch.pair.mapped_mask(radical,active,spinor)
        assert check==mask
        for ext,er,ei in forms.get(form,()):
            for rowid,(cr,ci) in rows.items():
                fr,fi=batch.multiply(phase,(er,ei))
                re,im=batch.multiply((fr,fi),(cr,ci))
                if re or im:
                    plus(pulled[ext][radical,active],rowid,re,im)
    return pulled


def count(query):
    return sum(len(rows) for by_key in query.values() for rows in by_key.values())


def main():
    assert not OUT.exists()
    spinor,inverse=source.source_maps()
    j6_rows,j6_paths=selected.target_rows(spinor)
    j7_masks,j7_path=j7.target_masks(spinor)
    j7_rows=[dict(row,target_type="16",w_covectors=((0,1),(2,-1)))
             for row in j7_masks]
    assert len(j6_rows)==89 and len(j7_rows)==44
    _,action=batch.probe.actions()
    counts={}
    for branch in ("36","84p","84n","126"):
        if branch in ("36","126"):
            continue
        q6=query(j6_rows,branch,action,spinor,inverse)
        q7=query(j7_rows,branch,action,spinor,inverse)
        counts[branch]=[count(q6),count(q7)]
    assert counts=={"84p":[0,0],"84n":[1040,833]},counts
    mutated=[dict(row,target_type="16",w_covectors=((0,1),(2,1)))
             for row in j7_masks]
    mutation=query(mutated,"84p",action,spinor,inverse)
    assert count(mutation)==833
    first=next((ext,key,rowid,value)
               for ext,by_key in mutation.items()
               for key,rows in by_key.items()
               for rowid,value in rows.items())
    batches=sorted(BASE.glob("theta12_k7_84p_j6_j7_copy*_v1.json"))
    items=[json.loads(path.read_text()) for path in batches]
    items.sort(key=lambda item:item["start"])
    position=0
    for item in items:
        assert item["passed"] and item["start"]==position
        position+=item["count"]
        assert all(not any(component[0] for row in column for component in row)
                   for column in item["j6_responses"]+item["j7_responses"])
    assert position==47
    bindings=[*j6_paths,j7_path,batch.W,batch.PHASE,batch.probe.ACTIONS,
              BASE/"theta12_source_highest_fast_k5_84.json",*batches]
    report={"schema":"direct-theta12-j6-j7-k7-84p-support-independent-v1",
            "passed":True,"target_rows":[89,44],
            "nonempty_preadjoint_coefficient_cells":counts,
            "k7_84p_all47_highest_responses_zero":True,
            "w16_copy2_sign_mutation":{"original_copy2_sign":-1,"mutated_copy2_sign":1,
                                     "mutated_nonempty_coefficient_cells":count(mutation),
                                     "first_nonzero":{"external_index":first[0],
                                                      "radical":list(first[1][0]),
                                                      "active":list(first[1][1]),
                                                      "target_row":first[2],
                                                      "coefficient":list(first[3])}},
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in bindings},
            "scope":"Independent selected-target preadjoint support and one W-covector sign mutation. Original k7/84p action is structurally zero before highest-basis contraction, despite allocated empty source-key buckets in earlier receipts. This covers 89 j6 and 44 j7 rows only, not all invariant targets or full lift."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
