#!/usr/bin/env python3
"""Independent full-output two-row h7 necessary rank binder."""
from __future__ import annotations

import hashlib
import json
from math import gcd
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
PRIMARY=P06/'actual-image-curvature-fourform-grade12-h7-post-h9-two-row-full-output-necessary.json'
OUT=P06/'actual-image-curvature-fourform-grade12-h7-post-h9-two-row-full-output-necessary-independent-audit.json'
PATHS={
 'first':P06/'actual-image-curvature-fourform-grade12-h7-full-output-necessary-independent-audit.json',
 'second':P06/'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-second-three-source-row-independent-audit.json',
 'h7_source':P06/'actual-image-curvature-fourform-grade12-h7-post-h5-global-target-independent-audit.json',
 'n6':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n6-row0-second-independent-audit.json',
 'n6_control':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n6-row0-second-control-independent-audit.json',
 'n4':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n4-row0-second-independent-audit.json',
 'n4_control':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n4-row0-second-control-independent-audit.json',
 'n2':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n2-row0-second-independent-audit.json',
 'n2_control':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n2-row0-second-control-independent-audit.json',
 'n0':P06/'actual-image-curvature-fourform-grade12-h7-full-output-n0-row0-second-independent-audit.json',
}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    primary=json.loads(PRIMARY.read_text())
    data={name:json.loads(path.read_text()) for name,path in PATHS.items()}
    assert primary['passed'] and all(x['passed'] for x in data.values())
    # Every claimed producer binding must match current bytes, including the
    # distinct second-row control paths rather than historical first-row paths.
    for path,hash_value in primary['input_sha256'].items():
        assert sha(ROOT/path)==hash_value,(path,hash_value,sha(ROOT/path))
    count_expected={'n2':[836,1733,836,1733],
                    'n4':[13286,25932,13286,25932],
                    'n6':[57415,110271,57415,110271]}
    for name,expected in count_expected.items():
        assert [entry['raw_target_weight_columns'] for entry in data[name]['entries']]==expected
        assert all(entry['all_rows_zero'] and entry['unit_input_output']==[0,296]
                   for entry in data[name]['entries'])
    assert data['n0']['rows'][0]['unit_input_output']==[0,296]
    assert all(e['selected_Fhat_row']==[0,0] for e in data['n0']['rows'][0]['sectors'])
    for name in ('n2_control','n4_control','n6_control'):
        ctrl=data[name]
        assert ctrl.get('row',ctrl.get('unit_input_output'))==[0,296]
        delta=ctrl.get('one_record_mutation_delta',ctrl.get('coefficient_one_to_two_mutation_delta'))
        assert any(x!='0' for x in delta)
    reports={}
    h7=data['h7_source']
    for branch in ('plus','minus'):
        r1=list(map(int,data['first']['selected_full_fhat_target_rows'][branch]))
        r2=list(map(int,data['second']['branches'][branch]['full_fhat_row']))
        assert r2[0]==r2[2]==0 and r2[1]!=0 and r1[0]!=0
        minor=r1[0]*r2[1]-r1[1]*r2[0]
        assert minor==int(primary['branches'][branch]['nonzero_two_by_two_minor_columns_0_1'])
        assert [r1,r2]==[list(map(int,x)) for x in primary['branches'][branch]['two_full_Fhat_T_right_Q_rows']]
        v1=[-r1[2],0,r1[0]]
        divisor=gcd(abs(v1[0]),abs(v1[2]))
        primitive=[x//divisor for x in v1]
        assert primitive==primary['branches'][branch]['primitive_survivor_in_post_h9_coordinates']
        assert sum(a*b for a,b in zip(r1,primitive))==0
        assert sum(a*b for a,b in zip(r2,primitive))==0
        basis=[e['active_source_coordinates'] for e in h7['branches'][branch]]
        m=9 if branch=='plus' else 1
        names=tuple(basis[0])
        source={name:primitive[0]*basis[0][name]
                     +primitive[2]*(basis[1][name]+m*basis[3][name]) for name in names}
        assert all(value==0 for value in source.values())
        reports[branch]={'two_by_two_minor':str(minor),'rank':2,
                         'primitive_survivor':primitive,
                         'all_six_h7_source_coordinates_zero':source}
    result={'schema':'p06-grade12-h7-two-row-full-output-necessary-independent-audit-v1',
            'passed':True,'post_h9_source_dimension':3,'necessary_remaining_dimension':1,
            'literal_input_outputs':[[0,32771],[0,296]],
            'height_six_correction_alternatives':['N6','s*N4','s^2*N2','s^3*N0'],
            'second_row_raw_weight_columns_checked_zero':{'N2':5138,'N4':78436,'N6':335372},
            'branches':reports,
            'scope':'Two full-PBW h7 necessary rows rank2 on the post-h9 three-plane in both branches; complete ambient h6 correction selected rows zero. Surviving line has all six h7 active source coordinates zero. Other heights, physical parameters, poles, C_sigma and full off-shell existence remain separate.',
            'input_sha256':{str(path.relative_to(ROOT)):sha(path) for path in (*PATHS.values(),PRIMARY)}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
