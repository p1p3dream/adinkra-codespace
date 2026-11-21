#!/usr/bin/env python3
"""Rebind the literal grade10 h0 row to a corrected exact source inventory."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
HEIGHT=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-v2.json'
HEIGHT_AUDIT=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-independent-audit.json'
OLD=P06/'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-selector-gate.json'
AUDIT=P06/'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade10-h0-exact-height-rebound-gate-v2.json'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    height,height_audit,old,audit=[json.loads(p.read_text()) for p in (HEIGHT,HEIGHT_AUDIT,OLD,AUDIT)]
    assert all(x['passed'] for x in (height,height_audit,old,audit))
    assert height['actual_h0_multiplicity']==1
    assert height['actual_h0_channel']=='q6 theta22 40010 primitive'
    assert old['complete_abstract_regular_source_dimension']==38
    assert old['full_Fhat_T_right_Q_row']['literal_input_output']==[32389,28566]
    assert old['full_Fhat_T_right_Q_row']['value']==473932800
    assert old['negative_height_regular_correction_absent']
    report={'schema':'p06-grade10-h0-exact-height-rebound-gate-v2','passed':True,
            'source_domain':'complete abstract38 homogeneous grade10 strict regular-G4 family',
            'corrected_height_basis':'Versioned exact h0/h2 source inventory, not archived double-counted generic bound.',
            'actual_h0_source':'primitive q6 theta22 40010 only',
            'full_Fhat_T_right_Q_row':old['full_Fhat_T_right_Q_row'],
            'mutation':old['one_coefficient_mutation'],
            'negative_height_regular_correction_absent':True,
            'necessary_conclusion':'The primitive q6 theta22 40010 coefficient is zero for every selector-compatible grade10 source on the common A prime.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (HEIGHT,HEIGHT_AUDIT,OLD,AUDIT)},
            'scope':'Repaired one-coefficient necessary gate only. Other37 channels, complete C_sigma kernel and higher selector heights remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
