#!/usr/bin/env python3
"""Unrestricted direct-Clifford W1/W3/W5 controls for corrected h12 image functional."""

from fractions import Fraction
import hashlib
import json
import sys
from pathlib import Path

sys.argv=[sys.argv[0],"1","plus"]
import p06_grade10_h12_corrected_image_factor_independent_v1 as ambient
from p06_grade10_h12_h11_lower_controls_independent_v1 import direct, multiply
from p06_selector_n1_128_live_total768_unit_rows import inverse_phys
from p06_selector_split_to_unit_fock_adapter import load_h
from p06_selector_split_to_unit_physical_adapter_audit import physical_basis
from vector_grade14_transverse_scalar_coordinate_charge_dual import read_join, JOIN


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
FACTOR=BASE/"actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json"
N1=[BASE/f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n1-{sign}-independent-v1.json"
    for sign in ("plus","minus")]
N3=[BASE/f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n3-{sign}-independent-v1.json"
    for sign in ("plus","minus")]
N5=[BASE/f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n5-{sign}-independent-v1.json"
    for sign in ("plus","minus")]
PREVIOUS=BASE/"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-controls-independent-v1.json"
OUT=BASE/"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-controls-independent-v2.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def main():
    assert not OUT.exists()
    factor=json.loads(FACTOR.read_text())
    assert factor["passed"]
    rotor=load_h()
    inputs={state:inverse_phys(state,rotor) for state in (0,1)}
    assert [len(inputs[0]),len(inputs[1])]==[256,128]
    _,join=read_join()
    controls=[]
    for sign in ("plus","minus"):
        weights=factor["branches"][sign]["primitive_integer_target_weights"]
        reverse=ambient.reverse_rows(weights)
        assert len(reverse[1])==7
        for word in ((0,),(0,1,14),(0,1,6,9,14)):
            total=[Fraction(0),Fraction(0)]
            contributing=0
            for input_state,inverse in inputs.items():
                for (active,radical),coefficient in inverse.items():
                    right=join[52].get(active^255)
                    if right is None:
                        continue
                    parity=(-1 if (active&0xaa).bit_count()&1 else 1)*(
                        -1 if active.bit_count()&1 else 1)
                    for radical_out,step in direct(word,radical).items():
                        for left_active,left in join[0].items():
                            image=physical_basis(left_active,radical_out,rotor)
                            selected=sum(value*image.get(state,0)
                                         for state,value in reverse[input_state].items())
                            if not selected:
                                continue
                            real,imag=multiply(right,left)
                            factor_value=coefficient*parity*step*selected
                            total[0]+=factor_value*real
                            total[1]+=factor_value*imag
                            contributing+=1
            assert any(total), (sign,word)
            controls.append({"branch":sign,"radical_degree":len(word),
                             "radical_word":list(word),"physical_left_right":[0,52],
                             "nonzero_contributors":contributing,
                             "exact_weighted_output":[str(x) for x in total],
                             "one_record_doubling_delta":[str(x) for x in total]})
    report={"schema":"p06-grade10-h12-corrected-image-factor-controls-independent-v1",
            "passed":True,"controls":controls,
            "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in
                            [FACTOR,JOIN,PREVIOUS,*N1,*N3,*N5]},
            "scope":"Independent unrestricted W1/W3/W5 physical tensor controls for the corrected full21 h12 image-factor functional. Both Fock inputs and the full seven-state PBW reverse for input1 output282 are included. Direct factorial Clifford actions and one-record doubling mutations are nonzero in both branches. Tensors lie outside raw type768 basis; no selector conclusion."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
