#!/usr/bin/env python3
"""Independent B4 character count for theta11 j4 target blocks."""
from __future__ import annotations

from collections import Counter
from hashlib import sha256
from pathlib import Path
import itertools
import json

import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_theta10_full_character_independent_audit import convolution,multiplicity,TARGETS

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta11_j4_target_character_independent_audit.json'

def main():
    weights=[tuple(spin.sw(i)) for i in range(16)]
    characters=[]
    for degree in (4,7):
        characters.append(Counter(tuple(sum(weights[i][a] for i in word) for a in range(4))
                                  for word in itertools.combinations(range(16),degree)))
    result=convolution(*characters)
    counts={typ:multiplicity(result,highest) for typ,highest in TARGETS.items()}
    assert counts=={'16':18,'128':53}
    receipt={'schema':'direct-splitting-fourform330-theta11-j4-target-character-independent-audit-v1',
             'passed':True,'exterior_degrees':[4,7],
             'weight_character_size':len(result),'highest_multiplicities':counts,
             'physical_target_dimension':4*counts['16']+2*counts['128'],
             'scope':'Exact B4 Weyl-character count only. Highest vectors, physical W320 pairing, theta11 momentum defect and theta12 correction are separate.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha256(OUT.read_bytes()).hexdigest(),counts)

if __name__=='__main__':main()
