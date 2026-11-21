#!/usr/bin/env python3
"""Check the geometric h2 source highest type and bind its nonzero row."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import p06_grade18_h3_type768_highest as spin

BASE=ROOT/'docs/11d-offshell-work/P06'
TARGET=BASE/'actual-image-curvature-fourform-grade22-common-parameter-selector-preflight.json'
OUT=BASE/'actual-image-curvature-fourform-grade22-h2-type768-highest-independent-audit.json'

def main():
    vectors=(0,1,2)
    spinor=0
    weight=tuple(sum(spin.vw(v)[i] for v in vectors)+spin.sw(spinor)[i] for i in range(4))
    assert weight==(3,3,3,1)
    for root in range(4):
        assert spin.spin_raise(spinor,root) is None
        for slot,v in enumerate(vectors):
            moved=spin.vector_raise(v,root)
            if moved is not None:
                changed=list(vectors);changed[slot]=moved[0]
                assert len(set(changed))<3
    target=json.loads(TARGET.read_text())
    assert target['passed']
    assert target['h2_F_T_right_r']['54817']==[[26898,93265920],[38433,-93265920]]
    report={'schema':'p06-grade22-h2-type768-highest-independent-audit-v1',
            'passed':True,'regular_parameter':target['source_relation'],
            'abstract_B_vectors':list(vectors),'radical_spinor':spinor,
            'doubled_highest_weight':list(weight),'all_four_raising_zero':True,
            'h2_nonzero_unit_row':[54817,26898,93265920],
            'target_sha256':hashlib.sha256(TARGET.read_bytes()).hexdigest(),
            'scope':'Checks B wedge r0 is total Spin9 768 highest and binds the saved h2 geometric target row. It does not audit all 20 correction channels, source C_sigma membership, or selector solvability.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())

if __name__=='__main__':main()
