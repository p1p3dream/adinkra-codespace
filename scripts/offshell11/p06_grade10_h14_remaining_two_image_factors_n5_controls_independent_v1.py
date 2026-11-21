#!/usr/bin/env python3
"""Unrestricted W5 controls for the two complementary h14 image factors."""

from fractions import Fraction
import hashlib
import json
import sys
from pathlib import Path

sys.argv=[sys.argv[0],"1","plus"]
import p06_grade10_h14_remaining_two_image_factors_independent_v1 as ambient
from p06_grade10_h12_h11_lower_controls_independent_v1 import direct, multiply
from p06_selector_n1_128_live_total768_unit_rows import inverse_phys
from p06_selector_split_to_unit_fock_adapter import load_h
from p06_selector_split_to_unit_physical_adapter_audit import physical_basis
from vector_grade14_transverse_scalar_coordinate_charge_dual import read_join, JOIN


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
FACTOR=BASE/"actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-v1.json"
OUT=BASE/"actual-image-curvature-fourform-grade10-h14-remaining-two-image-factors-n5-controls-independent-v1.json"
WORDS=((0,1,2,4,7),(0,1,2,3,14),(0,1,2,4,14),(0,1,6,9,14))
PAIRS=((0,52),(0,128),(52,128),(9,194))


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def control(word,left_index,right_index,inverses,join,rotor,reverse,action=direct):
    total=[[Fraction(0),Fraction(0)] for _ in range(2)]
    contributing=0
    for input_state,inverse in inverses.items():
        for (active,radical),coefficient in inverse.items():
            right=join[right_index].get(active^255)
            if right is None:
                continue
            parity=(-1 if (active&0xaa).bit_count()&1 else 1)*(
                -1 if active.bit_count()&1 else 1)
            for radical_out,step in action(word,radical).items():
                for left_active,left in join[left_index].items():
                    image=physical_basis(left_active,radical_out,rotor)
                    values=[sum(weight[k]*image.get(state,0)
                                for state,weight in reverse[input_state].items())
                            for k in range(2)]
                    if not any(values):
                        continue
                    real,imag=multiply(right,left)
                    factor=coefficient*parity*step
                    for k in range(2):
                        total[k][0]+=factor*values[k]*real
                        total[k][1]+=factor*values[k]*imag
                    contributing+=1
    return total,contributing


def main():
    assert not OUT.exists()
    factor=json.loads(FACTOR.read_text())
    assert factor["passed"]
    rotor=load_h()
    inverses={state:inverse_phys(state,rotor) for state in (0,2452)}
    _,join=read_join()
    results={}
    for sign in ("plus","minus"):
        weights=[entry["h14_weights"] for entry in factor["branches"][sign]["remaining_image_factors"]]
        reverse=ambient.reverse_rows(weights)
        controls=[]
        for word in WORDS:
            for left_index,right_index in PAIRS:
                values,count=control(word,left_index,right_index,inverses,join,rotor,reverse)
                if any(any(pair) for pair in values):
                    controls.append({"radical_word":list(word),"physical_left_right":[left_index,right_index],
                                     "exact_weighted_output":[[str(x) for x in pair] for pair in values],
                                     "nonzero_contributors":count,
                                     "one_record_doubling_delta":[[str(x) for x in pair] for pair in values]})
        assert controls,sign
        results[sign]=controls
    receipt={"schema":"p06-grade10-h14-remaining-two-image-factors-n5-controls-independent-v1",
             "passed":True,"controls":results,
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (FACTOR,JOIN)},
             "scope":"Unrestricted direct W5 physical tensor controls for two weighted h14 factors, both sign branches. One-record doubling gives the displayed nonzero delta. Outside raw type768 target-weight basis; no selector inference."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
