#!/usr/bin/env python3
"""Independent binder for the two grade18 hook first-selector gates."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
FILES={
 'combined':'actual-image-curvature-fourform-grade18-hook-ambient-n1-selector-gate.json',
 'source':'actual-image-curvature-fourform-grade18-full-eight-stream-rank.json',
 'source_audit':'actual-image-curvature-fourform-grade18-full-eight-independent-audit.json',
 'jets':'actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json',
 'target':'actual-image-selector-grade18-hook-target-independent-audit.json',
 'ambient_n1':'actual-image-curvature-fourform-grade22-all20-ambient-n1-selector-row.json',
 'ambient_n1_audit':'actual-image-curvature-fourform-grade22-all20-ambient-selector-independent-audit.json',
}
OUT=BASE/'actual-image-curvature-fourform-grade18-hook-combined-independent-audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    paths={name:BASE/file for name,file in FILES.items()}
    d={name:json.loads(path.read_text()) for name,path in paths.items()}
    assert all(x['passed'] for x in d.values())
    basis=d['source']['branches']['plus']['integer_kernel_basis']
    assert basis==d['source']['branches']['minus']['integer_kernel_basis'] and len(basis)==5
    assert basis[3][6]==13 and basis[4][7]==104
    assert all(basis[i][6]==basis[i][7]==0 for i in range(3))
    assert basis[3][7]==basis[4][6]==0
    heights={item['label']:min(b['height'] for b in item['blocks']) for item in d['jets']['entries']}
    assert heights=={'q3-20100':2,'q4-20010':0}
    outputs={entry['label']:entry['kernel_target_cell'] for entry in d['target']['entries']}
    assert outputs=={'q4-20010':-256988160,'q3-20100':1713254400}
    assert d['ambient_n1']['ambient_n1_total768_multiplicity']==20
    assert d['ambient_n1']['all_20_ambient_highest_split_kets_zero_before_Fhat']
    assert d['combined']['K4_height0_target']==[54817,26898,-256988160]
    assert d['combined']['K3_height2_target']==[54817,26898,1713254400]
    receipt={'schema':'p06-selector-grade18-hook-combined-independent-audit-v1',
             'passed':True,'source_kernel_dimension':5,
             'K4_h0_target':d['combined']['K4_height0_target'],
             'K3_h2_target':d['combined']['K3_height2_target'],
             'K4_no_negative_regular_correction':True,
             'K3_h1_only_N1_j0_correction':True,
             'complete_ambient_N1_type768_highest_lines':20,
             'all_20_N1_kets_zero_on_target_input':True,
             'consequence':'K4=K3=0 for first-selector-admissible combinations in the tested grade18 homogeneous regular-G4 constrained-source family.',
             'scope':'Two hook lines only; geometric K0,K1,K2 h4 correction remains open. No other grades, image-only descent, mixed architectures or off-shell theorem.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths.values()}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))
if __name__=='__main__':main()
