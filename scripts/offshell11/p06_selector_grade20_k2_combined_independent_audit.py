#!/usr/bin/env python3
"""Bind independent grade20 K2 ambient first-selector obstruction checks."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
FILES={
 'combined':'actual-image-curvature-fourform-grade20-k2-ambient-n0-selector-row.json',
 'character':'actual-image-selector-n0-ambient-total768-independent-character.json',
 'source':'actual-image-selector-n0-total768-highest-physical-sources.json',
 'source_audit':'actual-image-selector-n0-highest-physical-independent-audit.json',
 'row':'actual-image-selector-n0-two-highest-row-independent-audit.json',
 'target':'actual-image-selector-grade20-k2-target-independent-audit.json',
}
OUT=BASE/'actual-image-curvature-fourform-grade20-k2-combined-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    paths={name:BASE/file for name,file in FILES.items()}
    data={name:json.loads(path.read_text()) for name,path in paths.items()}
    assert all(value['passed'] for value in data.values())
    assert data['character']['total_multiplicity']==2
    assert len(data['source']['entries'])==2
    assert len(data['source_audit']['entries'])==2
    assert all(e['highest_support']==11 and e['free_records']==272
               for e in data['source_audit']['entries'])
    assert all(e['selected_input_split_ket_support']==0 and e['positive_control_split_ket_support']>0
               for e in data['row']['entries'])
    assert data['target']['K2_target_cell']==302016000
    assert data['target']['q3_target_cell']==686400
    assert data['combined']['all_two_ambient_highest_split_kets_zero_before_Fhat']
    assert data['combined']['geometric_K2_target']==302016000
    assert data['combined']['unit_input_output']==[54817,31638]
    # h0=N+2j, N,j≥0, so only N0,j0. Spin9 semisimplicity lets a preimage
    # of a highest-type target be highest-projected into the two-line source.
    receipt={'schema':'p06-selector-grade20-k2-combined-independent-audit-v1',
             'passed':True,'tested_line':'K2 only',
             'h1_target_row':[54817,31638,302016000],
             'h0_ambient_type768_multiplicity':2,
             'both_highest_operator_kets_zero_on_input':True,
             'both_highest_positive_split_controls':True,
             'height_argument':'h=N+2ord_s; regular h0 requires N0 and ord_s0',
             'representation_argument':'The target is Spin9 highest type768. Any ambient preimage can be highest-projected by semisimplicity and Fhat equivariance. The complete two-line highest source has zero operator ket at input54817, while target output31638 is nonzero.',
             'scope':'Excludes K2 at the first selector equation for the tested homogeneous grade20 strict regular-G4 constrained-source family. K0/K1, other grades, image-only descent and mixed architectures remain open.',
             'input_sha256':{str(path.relative_to(ROOT)):sha(path) for path in paths.values()}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))

if __name__=='__main__':main()
