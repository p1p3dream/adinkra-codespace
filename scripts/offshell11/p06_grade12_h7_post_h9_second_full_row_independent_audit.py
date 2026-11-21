#!/usr/bin/env python3
"""Independent second full-PBW h7 charge-one row on the post-h9 source three-plane."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade12_h5_post_h13_target_independent_audit import local_options, read_payload, transform
from p06_grade14_h4_three_source_independent_audit import word_action

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
SPLIT=P06/'actual-image-curvature-fourform-grade12-h7-post-h5-q2-n7-basis2-split-numerator.bin'
UNIT=P06/'actual-image-curvature-fourform-grade12-h7-post-h5-q2-basis2-combined-unit.bin'
OPTIONS=P06/'actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin'
H7=P06/'actual-image-curvature-fourform-grade12-h7-post-h5-global-target-independent-audit.json'
H9=P06/'actual-image-curvature-fourform-grade12-h9-post-h5-necessary-reduction-independent-audit.json'
ONE=P06/'actual-image-curvature-fourform-grade12-h7-full-output-canary-independent-audit.json'
PRIMARY=P06/'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-second-three-source-row.json'
OUT=P06/'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-second-three-source-row-independent-audit.json'
NAMES=('q2-theta16-00010','q2-theta16-00010-extra','q2-theta16-10100',
       'q4-theta20-00010','q6-theta24-00010','q8-theta28-00010')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    h7=json.loads(H7.read_text());h9=json.loads(H9.read_text())
    first=json.loads(ONE.read_text());primary=json.loads(PRIMARY.read_text())
    assert all(x['passed'] for x in (h7,h9,first,primary))
    split=read_payload(SPLIT,b'P06F14O1')
    unit,_=transform(split,local_options(OPTIONS))
    saved=read_payload(UNIT,b'P06F14O1')
    assert unit==saved and len(unit)==1092140
    pre=0;actions=0
    for mask,coefficient in unit.items():
        value,middle=word_action(mask,32768)
        if value:
            actions+=1
            if middle==296:pre+=coefficient*value
    combo=-660*pre
    assert combo==-254883874524364800
    # The four geometric channels are independently transformed from their
    # manifest split sources; none has a direct word action into state296.
    import json as _json
    manifest=_json.loads((P06/'actual-image-curvature-fourform-grade12-h7-twelve-source-manifest.json').read_text())
    entries={entry['name']:entry for entry in manifest['entries']}
    geom={}
    for name in (NAMES[0],*NAMES[3:]):
        entry=entries[name]
        source=read_payload(ROOT/entry['payload'],entry['payload_magic'].encode())
        transformed,_=transform(source,local_options(OPTIONS))
        value=0
        for mask,coefficient in transformed.items():
            step,middle=word_action(mask,32768)
            if middle==296:value+=coefficient*step
        geom[name]=-660*value
    assert all(value==0 for value in geom.values())
    reports={}
    for branch in ('plus','minus'):
        basis=[entry['active_source_coordinates'] for entry in h7['branches'][branch]]
        row=list(map(int,h9['post_h5_h9_target_row'][branch]))
        assert row[0]==row[2]==0
        factor=9 if branch=='plus' else 1
        assert row[1]+factor*row[3]==0
        source_vectors=[basis[0],basis[2],
                        {name:basis[1][name]+factor*basis[3][name] for name in NAMES}]
        outputs=[]
        for index,v in enumerate(source_vectors):
            special=v[NAMES[1]]
            qfactor=special//(-8695908)
            assert special==qfactor*(-8695908)
            assert v[NAMES[2]]==qfactor*1534572
            residual_q2=v[NAMES[0]]-qfactor*(-573510017)
            total=qfactor*combo+residual_q2*geom[NAMES[0]]
            details={'q2_combination_multiplier':qfactor,'remaining_geometric_q2_coefficient':residual_q2}
            for name,relative in zip(NAMES[3:],(4,16,64)):
                total+=relative*v[name]*geom[name]
            outputs.append(total)
            original=primary['branches'][branch]['source_decompositions'][index]
            assert details=={key:original[key] for key in details}
        assert outputs==list(map(int,primary['branches'][branch]['full_fhat_target_row']))
        assert outputs[0]==outputs[2]==0
        reports[branch]={'post_h9_source_dimension':3,'full_fhat_row':list(map(str,outputs)),
                         'second_generator_q2_combo_multiplier':1 if branch=='plus' else 21}
    report={'schema':'p06-grade12-h7-post-h9-second-full-row-independent-audit-v1','passed':True,
            'literal_unit_input':0,'literal_full_fhat_output':296,
            'q2_combined_split_support':len(split),'q2_combined_unit_support':len(unit),
            'q2_unit_source_actions_on_right_ket':actions,
            'q2_combined_raw_Fhat_T_right_Q_cell':str(combo),'branches':reports,
            'scope':'Exact second full-PBW selected h7 row on the post-h9 necessary three-plane. It is not the charge-six projection. Ambient h6 correction and full selector remain separate.',
            'input_sha256':{str(path.relative_to(ROOT)):sha(path)
                            for path in (SPLIT,UNIT,OPTIONS,H7,H9,ONE,PRIMARY)}}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
