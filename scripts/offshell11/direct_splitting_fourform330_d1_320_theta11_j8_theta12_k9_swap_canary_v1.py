#!/usr/bin/env python3
"""Bounded exact factor-swap and physical pivot canary for j8/k9."""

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
TARGET=BASE/"theta11_target_highest_fast_j3_16.json"
SOURCE=BASE/"theta12_source_highest_fast_k3_84.json"
PIVOT=BASE/"theta11_pair_j3_16.json"
W=BASE/"theta9_w320_dual_pairing.json"
PRE=BASE/"theta11_j8_theta12_k9_preflight_v1.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    assert json.loads(PRE.read_text())["passed"]
    target=prior.first_vector(TARGET)
    source=prior.first_vector(SOURCE)
    assert target and source
    assert prior.raising_residual(target,1)==[0]*4
    assert prior.raising_residual(source,1)==[0]*4
    target_swap=prior.swapped(target,1)  # (-1)^(3*8)=+1
    source_swap=prior.swapped(source,-1) # (-1)^(3*9)=-1
    assert prior.raising_residual(target_swap,1)==[0]*4
    assert prior.raising_residual(source_swap,1)==[0]*4
    assert all(len(r)==8 and len(a)==3 for r,a,_ in target_swap)
    assert all(len(r)==9 and len(a)==3 for r,a,_ in source_swap)
    pivot=json.loads(PIVOT.read_text())["exterior_pivot_rows"][0]
    key=(tuple(pivot["radical"]),tuple(pivot["active"]))
    coefficient=next(Fraction(*v) if isinstance(v,list) else Fraction(v)
                     for r,a,v in target if (tuple(r),tuple(a))==key)
    assert coefficient==pivot["abstract_coefficient"]
    spinor,_=guided.source_maps()
    old_mask,old_phase=pair.mapped_mask(*key,spinor)
    new_mask,new_phase=pair.mapped_mask(key[1],key[0],spinor)
    assert old_mask==pivot["physical_mask"]
    assert list(old_phase)==pivot["physical_phase"]
    assert (old_mask&65535).bit_count()==3
    assert (new_mask&65535).bit_count()==8
    covector=json.loads(W.read_text())["highest_covectors"]["16"]["covector_rows"][0]
    _,inverse=probe.action_tables()
    action=None
    for flat,wr,wi in covector:
        a,alpha=divmod(flat,32)
        for beta in range(32):
            if new_mask>>beta&1:continue
            for form,ar,ai in inverse[a,alpha,beta]:
                source_mask=new_mask|(1<<beta)
                orientation=-1 if (source_mask&((1<<beta)-1)).bit_count()%2 else 1
                re=orientation*(wr*ar-wi*ai)
                im=orientation*(wr*ai+wi*ar)
                if re or im:
                    action={"a":a,"alpha":alpha,"deleted_spinor":beta,
                            "external_form_index":form,"source_mask":source_mask,
                            "target_mask":new_mask,
                            "projected_action_coefficient":[re,im]}
                    break
            if action:break
        if action:break
    assert action
    paired,metric=batch.image.inverse_form_metric((0,1,2))
    assert paired==(6,7,8) and metric==-4
    report={
        "schema":"direct-splitting-fourform330-theta11-j8-theta12-k9-swap-canary-v1",
        "passed":True,
        "target_first_seed_support":len(target),
        "source_84_first_seed_support":len(source),
        "target_swapped_degree":[8,3],
        "source_swapped_degree":[9,3],
        "target_swap_sign":1,
        "source_swap_sign":-1,
        "all_four_root_residuals_before_and_after":[0,0,0,0],
        "target_pivot":{"old_mask":old_mask,"new_mask":new_mask,
                        "old_phase":list(old_phase),
                        "new_phase":list(new_phase),
                        "abstract_coefficient":[coefficient.numerator,coefficient.denominator]},
        "physical_d0_action_cell":action,
        "external_84_hodge_control":{"input":[0,1,2],
                                     "paired":list(paired),"metric":metric},
        "bindings":{str(path.relative_to(ROOT)):digest(path)
                    for path in (TARGET,SOURCE,PIVOT,W,PRE)},
        "boundary":"One target and one source highest seed under signed factor swap, all four roots, one physical target mask/action cell and one Hodge control. Full bases, target pairing and first-lift image remain open.",
    }
    output=BASE/"theta11_j8_theta12_k9_swap_canary_v1.json"
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),
                      "supports":[len(target),len(source)]}))


if __name__=="__main__":main()
