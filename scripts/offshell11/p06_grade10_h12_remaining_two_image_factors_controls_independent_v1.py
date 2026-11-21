#!/usr/bin/env python3
"""Unrestricted direct controls for two complementary h12 Fhat factors."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
sys.argv=[sys.argv[0],"1","plus"]
import p06_grade10_h12_remaining_two_image_factors_independent_v1 as ambient
import p06_grade10_h14_remaining_two_image_factors_n5_controls_independent_v1 as control_api
from p06_grade10_h12_h11_lower_controls_independent_v1 import direct
from p06_selector_n6_radial_wedge_independent_audit import wedge
from p06_selector_n1_128_live_total768_unit_rows import inverse_phys
from p06_selector_split_to_unit_fock_adapter import load_h, ROTOR
from vector_grade14_transverse_scalar_coordinate_charge_dual import read_join, JOIN
import p06_grade24_h3_f1_probe as fock

BASE=ROOT/"docs/11d-offshell-work/P06"
FACTOR=BASE/"actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-v1.json"
OUT=BASE/"actual-image-curvature-fourform-grade10-h12-remaining-two-image-factors-controls-independent-v1.json"
WORDS=((0,), (0,1,14), (0,1,6,9,14),
       (0,1,2,3,4,5,14), (0,1,2,3,4,5,6,9,14),
       (0,1,2,3,4,5,6,7,8,9,14))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    factor=json.loads(FACTOR.read_text())
    assert factor["passed"]
    rotor=load_h()
    inverses={state:inverse_phys(state,rotor) for state in (0,1)}
    assert [len(inverses[0]),len(inverses[1])]==[256,128]
    _,join=read_join()
    radical_states={radical for inverse in inverses.values() for active,radical in inverse}
    checks=[]
    for sign in ("plus","minus"):
        weights=[entry["h12_weights"] for entry in factor["branches"][sign]["remaining_image_factors"]]
        assert len(weights)==2 and all(len(row)==9 for row in weights)
        reverse=ambient.reverse_rows(weights)
        assert len(reverse[0])==8 and len(reverse[1])==7
        for word in WORDS:
            for state in radical_states:
                actual=dict(ambient.wick(word,state))
                assert actual==dict(wedge(word,state))
                if len(word)<=5:
                    assert actual==direct(word,state)
            values,count=control_api.control(word,0,52,inverses,join,rotor,reverse,
                                              lambda w,state:dict(ambient.wick(w,state)))
            assert count and all(any(pair) for pair in values)
            checks.append({"branch":sign,"radical_degree":len(word),
                           "radical_word":list(word),"physical_left_right":[0,52],
                           "exact_weighted_output":[[str(x) for x in pair] for pair in values],
                           "nonzero_contributors":count,
                           "one_record_doubling_delta":[[str(x) for x in pair] for pair in values],
                           "chevalley_wedge_state_checks":len(radical_states),
                           "direct_factorial_state_checks":len(radical_states) if len(word)<=5 else 0})
    assert len(checks)==12
    report={"schema":"p06-grade10-h12-remaining-two-image-factors-controls-independent-v1",
            "passed":True,"controls":checks,
            "input_sha256":{str(path.relative_to(ROOT)):digest(path)
                            for path in (FACTOR,JOIN,ROTOR,fock.PBW)},
            "scope":"Unrestricted physical L0/R52 direct Clifford W1/3/5/7/9/11 controls for both remaining h12 weighted Fhat factors and both sign branches. Chevalley and wedge actions agree on every participating radical state; low degrees also match direct factorial action. Both weighted responses are nonzero at every degree, with one-record doubling mutations. These tensors are outside raw type768 target-weight basis, so no selector inference."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
