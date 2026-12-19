#!/usr/bin/env python3
"""Certify grouped-full to interleaved-selected j7 target row order."""

from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

def digest(path):return sha256(path.read_bytes()).hexdigest()

def main():
    spinor,_=old.source_maps()
    pair16=json.loads((BASE/'theta11_pair_j4_16.json').read_text())
    pair128=json.loads((BASE/'theta11_pair_j4_128.json').read_text())
    assert pair16['passed'] and pair128['passed']
    full=[]
    for typ,receipt,copies in (('16',pair16,4),('128',pair128,2)):
        for copy in range(copies):
            for pivot in receipt['exterior_pivot_rows']:
                mask,phase=batch.pair.mapped_mask(tuple(pivot['active']),
                                                  tuple(pivot['radical']),spinor)
                full.append((typ,copy,pivot['copy'],mask,tuple(phase)))
    assert len(full)==178
    selected=[]
    for pivot in pair16['exterior_pivot_rows']:
        mask,phase=batch.pair.mapped_mask(tuple(pivot['active']),
                                          tuple(pivot['radical']),spinor)
        for copy in (1,3):selected.append(('16',copy,pivot['copy'],mask,tuple(phase)))
    for pivot in pair128['exterior_pivot_rows']:
        mask,phase=batch.pair.mapped_mask(tuple(pivot['active']),
                                          tuple(pivot['radical']),spinor)
        selected.append(('128',0,pivot['copy'],mask,tuple(phase)))
    permutation=[18*copy+i for i in range(18) for copy in (1,3)]+list(range(72,125))
    assert len(selected)==len(permutation)==89
    assert [full[i] for i in permutation]==selected
    canonical=json.dumps(selected,sort_keys=True,separators=(',',':')).encode()
    report={'schema':'strict330-j7-selected-row-permutation-v1','passed':True,
            'scope':'Exact target label/mask/phase permutation only. No operator response or lift claim.',
            'full_target_complex_rows':178,'selected_target_complex_rows':89,
            'selected_to_full_row_permutation':permutation,
            'selected_target_canonical_sha256':sha256(canonical).hexdigest(),
            'pair16_sha256':digest(BASE/'theta11_pair_j4_16.json'),
            'pair128_sha256':digest(BASE/'theta11_pair_j4_128.json'),
            'script_sha256':digest(Path(__file__))}
    output=BASE/'theta12_j7_selected_permutation_preflight_v1.json'
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(output.relative_to(ROOT)),
                      'sha256':digest(output),
                      'selected_target_sha256':sha256(canonical).hexdigest()}))

if __name__=='__main__':main()
