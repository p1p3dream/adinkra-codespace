#!/usr/bin/env python3
"""Bounded signed-complement and physical-action canaries at j9/k9/k10."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_theta11_j6_theta12_k7_swap_canary_independent_v1 as prior
import direct_splitting_fourform330_d1_320_theta11_pair_sector as pair
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as guided
import direct_splitting_fourform330_d1_320_theta11_residual_probe as probe
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
TARGET=BASE/"theta11_target_highest_fast_j2_16.json"
SOURCE9=BASE/"theta12_source_highest_fast_k3_84.json"
SOURCE10=BASE/"theta12_source_highest_fast_k2_84.json"
PIVOT=BASE/"theta11_pair_j2_16.json"
W=BASE/"theta9_w320_dual_pairing.json"
PRE=BASE/"theta12_j9_j7scalar_preflight_v1.json"


def digest(path):return sha256(path.read_bytes()).hexdigest()


def main():
    assert json.loads(PRE.read_text())["passed"]
    old_target=prior.first_vector(TARGET)
    old9=prior.first_vector(SOURCE9)
    old10=prior.first_vector(SOURCE10)
    assert old_target and old9 and old10
    for vector in (old_target,old9,old10):
        assert prior.raising_residual(vector,1)==[0]*4
    target=prior.swapped(old_target,1)  # (-1)^(2*9)=+1
    source9=prior.swapped(old9,-1)      # (-1)^(3*9)=-1
    source10=prior.swapped(old10,1)     # (-1)^(2*10)=+1
    for vector in (target,source9,source10):
        assert prior.raising_residual(vector,1)==[0]*4
    assert all((len(r),len(a))==(9,2) for r,a,_ in target)
    assert all((len(r),len(a))==(9,3) for r,a,_ in source9)
    assert all((len(r),len(a))==(10,2) for r,a,_ in source10)
    pivot=json.loads(PIVOT.read_text())["exterior_pivot_rows"][0]
    key=(tuple(pivot["radical"]),tuple(pivot["active"]))
    coefficient=next(Fraction(*v) if isinstance(v,list) else Fraction(v)
                     for r,a,v in old_target if (tuple(r),tuple(a))==key)
    spinor,inverse_spinor=guided.source_maps()
    old_mask,old_phase=pair.mapped_mask(*key,spinor)
    new_mask,new_phase=pair.mapped_mask(key[1],key[0],spinor)
    assert old_mask==pivot["physical_mask"]
    assert list(old_phase)==pivot["physical_phase"]
    assert (old_mask&65535).bit_count()==2
    assert (new_mask&65535).bit_count()==9
    highest=json.loads(W.read_text())["highest_covectors"]["16"]["covector_rows"]
    _,inverse=probe.action_tables()
    actions={}
    for degree,copy,source_factor in ((9,0,1),(10,1,0)):
        action=None
        for flat,wr,wi in highest[copy]:
            a,alpha=divmod(flat,32)
            for beta in range(32):
                if new_mask>>beta&1 or inverse_spinor[beta][0]!=source_factor:
                    continue
                source_mask=new_mask|(1<<beta)
                orientation=(-1 if (source_mask&((1<<beta)-1)).bit_count()%2
                             else 1)
                for form,ar,ai in inverse[a,alpha,beta]:
                    re=orientation*(wr*ar-wi*ai)
                    im=orientation*(wr*ai+wi*ar)
                    if re or im:
                        action={"w16_copy":copy,"a":a,"alpha":alpha,
                                "deleted_spinor":beta,
                                "external_form_index":form,
                                "source_mask":source_mask,
                                "target_mask":new_mask,
                                "projected_action_coefficient":[re,im]}
                        break
                if action:break
            if action:break
        assert action
        radical_count=sum(bool(source_mask>>i&1)
                          for i in range(32) if inverse_spinor[i][0]==0)
        assert radical_count==degree
        actions[str(degree)]=action
    paired,metric=batch.image.inverse_form_metric((0,1,2))
    assert paired==(6,7,8) and metric==-4
    report={
        "schema":"strict330-theta11-j9-theta12-k9-k10-swap-canary-v1",
        "passed":True,
        "target_first_seed_support":len(old_target),
        "source_k9_84_first_seed_support":len(old9),
        "source_k10_84_first_seed_support":len(old10),
        "target_swapped_degree":[9,2],
        "source_swapped_degrees":[[9,3],[10,2]],
        "swap_signs":{"target_j2_to_j9":1,"source_k3_to_k9":-1,
                      "source_k2_to_k10":1},
        "all_four_root_residuals_before_and_after":[0,0,0,0],
        "target_pivot":{"old_mask":old_mask,"new_mask":new_mask,
                        "old_phase":list(old_phase),"new_phase":list(new_phase),
                        "abstract_coefficient":[coefficient.numerator,
                                                coefficient.denominator]},
        "physical_d0_action_cells":actions,
        "external_84_hodge_control":{"input":[0,1,2],
                                     "paired":list(paired),"metric":metric},
        "bindings":{str(path.relative_to(ROOT)):digest(path)
                    for path in (TARGET,SOURCE9,SOURCE10,PIVOT,W,PRE,Path(__file__))},
        "boundary":"First highest seed in each of three abstract sectors, all four roots, two physical projected-D action cells and one Hodge control. Full bases, source/target pairing and j9 lift quotient remain open.",
    }
    output=BASE/"theta11_j9_theta12_k9_k10_swap_canary_v1.json"
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),
                      "supports":[len(old_target),len(old9),len(old10)]}))


if __name__=="__main__":main()
