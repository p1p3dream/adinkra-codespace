#!/usr/bin/env python3
"""Independent one-sided grade22 selector-row implication from complete h1 ambient type."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
FILES={
 'producer':'actual-image-curvature-fourform-grade22-all20-ambient-n1-selector-row.json',
 'criterion':'actual-image-curvature-fourform-grade24-selector-weight-preflight.json',
 'character':'actual-image-selector-n1-ambient-total768-independent-character.json',
 'source128':'actual-image-selector-n1-128-all10-row-independent-audit.json',
 'source84':'actual-image-selector-n1-84-all10-row-independent-audit.json',
 'source44':'actual-image-selector-n1-44-both-row-independent-audit.json',
 'target':'actual-image-curvature-fourform-grade22-common-parameter-independent-audit.json',
 'target_type':'actual-image-curvature-fourform-grade22-h2-type768-highest-independent-audit.json',
}
OUT=P06/'actual-image-curvature-fourform-grade22-all20-ambient-selector-independent-audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    paths={k:P06/v for k,v in FILES.items()}
    data={k:json.loads(p.read_text()) for k,p in paths.items()}
    assert all(d['passed'] for d in data.values())
    criterion=data['criterion']['exact_radical_preimage_criterion']
    assert 'F(1) C_(h-1)=R(1) F(1) B_h' in criterion
    candidates=[(n,j) for n in range(0,33) for j in range(0,17) if n+2*j==1]
    assert candidates==[(1,0)]
    matrix=data['character']['multiplicity_by_left_right']
    assert sum(sum(r.values()) for r in matrix.values())==20
    sectors={'source128':10,'source84':8,'source44':2}
    for key,count in sectors.items():
        entries=data[key]['entries']
        assert len(entries)==count
        assert all(e.get('split_ket_support',e.get('split_ket_support_on_unit54817'))==0 for e in entries)
    assert data['target_type']['doubled_highest_weight']==[3,3,3,1]
    assert data['target']['h2_F_T_right_r']['54817'][0]==[26898,93265920]
    assert data['producer']['geometric_right_q_target_coefficient']==93265920
    result={'schema':'p06-grade22-all20-ambient-selector-independent-audit-v1',
            'passed':True,'necessary_selector_height':2,
            'possible_regular_source_height1_pairs':candidates,
            'ambient_type768_source_multiplicity':20,
            'independent_zero_ket_counts':sectors,
            'unit_target_row':[54817,26898,93265920],
            'bounded_implication':'No regular ambient h1 source can map under Fhat to this pure type768 h2 right-charge target. Therefore the tested homogeneous grade22 strict regular-G4 constrained-source line fails this necessary selector equation, regardless of C_sigma membership.',
            'scope':'One tested grade22 line and one common regular four-form parameter. Uses archived Spin9 equivariance and semisimplicity, complete triple-Morita h1 factor, and no negative s-powers. No statement about other grades, cross-grade combinations, image-only descent or off-shell completion.',
            'input_sha256':{k:sha(p) for k,p in paths.items()}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))

if __name__=='__main__':main()
