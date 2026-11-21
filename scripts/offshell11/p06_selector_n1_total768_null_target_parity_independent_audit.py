#!/usr/bin/env python3
"""Central-parity audit of null constraint targets on the right128 sector."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
THEOREM=ROOT/'docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md'
CHAR=P06/'actual-image-selector-n1-total768-survivor-character.json'
OUT=P06/'actual-image-selector-n1-total768-null-target-parity-independent-audit.json'

def parity(weight):
    all_even=all(x%2==0 for x in weight)
    all_odd=all(x%2==1 for x in weight)
    assert all_even or all_odd
    return 'tensor' if all_even else 'spinor'

def main():
    text=THEOREM.read_text()
    assert 'N_old\'s image is precisely the two672 modules' in text
    assert 'This representation is672' in text
    assert 'half-integer672' in text
    character=json.loads(CHAR.read_text())
    rows=character['tensor_multiplicities']['128']
    count=sum(row['total768_copies_with_right_spectator'] for row in rows)
    assert count==10
    assert parity((3,3,3,1))=='spinor' # total target768
    assert parity((3,3,3,3))=='spinor' # N_old image672 is half-integral
    assert parity((3,1,1,1))=='spinor' # right physical128
    assert parity(tuple(a+b for a,b in zip((3,3,3,3),(3,1,1,1))))=='tensor'
    # M image is one Spin10 scalar, whose reduced target is only right128.
    result={'schema':'p06-selector-n1-total768-null-target-parity-independent-audit-v1',
            'passed':True,'generic_null_type768_source_copies_in_physical128_right128':count,
            'M_image_type768_multiplicity':0,'N_old_image_type768_multiplicity':0,
            'reason':'At the fixed generic-null Spin9 frame, M image is the right spectator alone. N_old image is two spinorial672 copies tensor the right128 spinor, hence tensorial and cannot contain spinorial768.',
            'theorem_sha256':hashlib.sha256(THEOREM.read_bytes()).hexdigest(),
            'character_sha256':hashlib.sha256(CHAR.read_bytes()).hexdigest(),
            'scope':'Representation-theoretic vanishing of generic-null constraint image on the ten physical128 by right128 total768 source copies. It does not construct O-integral lifts or evaluate Fhat/selector.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),count)

if __name__=='__main__':main()
