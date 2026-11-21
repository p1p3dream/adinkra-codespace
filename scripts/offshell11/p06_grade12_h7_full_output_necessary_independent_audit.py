#!/usr/bin/env python3
"""Independent necessary 3-to-2 binder for grade12 h7 full-output row."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade12-h7-full-output-necessary-independent-audit.json'
PRIMARY=P06/'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-necessary-reduction.json'
PATHS={
    'target':P06/'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-three-source-row-independent-audit.json',
    'highest':P06/'actual-image-curvature-fourform-grade22-h2-type768-highest-independent-audit.json',
    'n6':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n6-row0-independent-audit.json',
    'n6_control':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n6-row0-control-independent-audit.json',
    'n4':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n4-row0-independent-audit.json',
    'n4_control':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n4-row0-control-independent-audit.json',
    'n2':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n2-row0-independent-audit.json',
    'n2_control':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n2-row0-control-independent-audit.json',
    'n0':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n0-row0-independent-audit.json',
}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    data={name:json.loads(path.read_text()) for name,path in PATHS.items()}
    assert all(v['passed'] for v in data.values())
    target=data['target']
    assert (target['literal_unit_input'],target['literal_full_fhat_output'])==(0,32771)
    row={branch:list(map(int,target['branches'][branch]['full_fhat_row'])) for branch in ('plus','minus')}
    assert row['plus']==[83816391471267840,5643009690729185280,5252127601459200]
    assert row['minus']==[83816391471267840,117372563672562401280,-15756382804377600]
    counts={}
    expected={'n2':[836,1733,836,1733],
              'n4':[13286,25932,13286,25932],
              'n6':[57415,110271,57415,110271]}
    for name,values in expected.items():
        entries=data[name]['entries']
        got=[entry['raw_target_weight_columns'] for entry in entries]
        assert got==values and all(entry['all_rows_zero'] for entry in entries)
        assert all(entry['unit_input_output']==[0,32771] for entry in entries)
        counts[name]=sum(got)
    assert counts=={'n2':5138,'n4':78436,'n6':335372}
    n0=data['n0']['rows']
    assert len(n0)==1 and n0[0]['unit_input_output']==[0,32771]
    assert len(n0[0]['sectors'])==2 and all(x['selected_Fhat_row']==[0,0] for x in n0[0]['sectors'])
    for name in ('n2_control','n4_control','n6_control'):
        control=data[name]
        assert control['passed'] and control.get('row',control.get('unit_input_output'))==[0,32771]
        delta=control.get('one_record_mutation_delta',control.get('coefficient_one_to_two_mutation_delta'))
        assert any(x!='0' for x in delta)
    primary=json.loads(PRIMARY.read_text())
    assert primary['passed']
    for branch in ('plus','minus'):
        entry=primary['branches'][branch]
        assert list(map(int,entry['full_Fhat_T_right_Q_row']))==row[branch]
        assert entry['exact_row_rank']==1 and entry['necessary_remaining_dimension']==2
        kernel=entry['primitive_kernel_basis_in_post_h9_coordinates']
        assert len(kernel)==2 and all(len(v)==3 for v in kernel)
        assert all(sum(a*b for a,b in zip(v,row[branch]))==0 for v in kernel)
        assert any(kernel[0][i]*kernel[1][j]!=kernel[0][j]*kernel[1][i]
                   for i in range(3) for j in range(i+1,3))
    # At h=6, N is even and nonnegative, hence exactly N6, sN4, s²N2,
    # s³N0. The N2/N4/N6 raw target-weight tensors contain every physical
    # quotient source, and N0 has exactly two highest lines.
    report={'schema':'p06-grade12-h7-full-output-necessary-independent-audit-v1',
            'passed':True,'source_dimension_after_h9':3,
            'height_six_ambient_correction_alternatives':['N6','s*N4','s^2*N2','s^3*N0'],
            'raw_weight_columns_checked_zero':counts,'n0_highest_lines_checked_zero':2,
            'literal_unit_row':[0,32771],
            'selected_full_fhat_target_rows':{key:list(map(str,value)) for key,value in row.items()},
            'selected_target_rank_both_branches':1,'necessary_source_dimension_after_row':2,
            'scope':'Strict homogeneous grade12 regular-G4 common-parameter necessary selector row on the post-h9 three-plane. The selected charge-one full-Fhat target is nonzero in both branches and every ambient h6 correction alternative has zero selected row. Other outputs, heights, C_sigma liftability and full off-shell existence remain separate.',
            'input_sha256':{str(path.relative_to(ROOT)):sha(path) for path in (*PATHS.values(),PRIMARY)}}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
