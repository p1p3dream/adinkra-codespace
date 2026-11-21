#!/usr/bin/env python3
"""Reject the incomplete three-source grade10 h2 selector inference."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OLD_HEIGHT=P06/'actual-image-curvature-fourform-grade10-h2-filtered-height-inventory.json'
OLD_GATE=P06/'actual-image-curvature-fourform-grade10-q5-h2-three-hook-necessary-gate.json'
CORRECTED_HEIGHT=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-v2.json'
CORRECTED_TARGET=P06/'actual-image-curvature-fourform-grade10-h2-complete-four-source-dual-target.json'
CORRECTED_GATE=P06/'actual-image-curvature-fourform-grade10-h2-complete-four-source-necessary-gate-v2.json'
OUT=P06/'actual-image-curvature-fourform-grade10-h2-three-hook-supersession-rejection.json'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    old_height,old_gate,height,target,gate=[json.loads(p.read_text()) for p in
        (OLD_HEIGHT,OLD_GATE,CORRECTED_HEIGHT,CORRECTED_TARGET,CORRECTED_GATE)]
    assert all(x['passed'] for x in (old_height,old_gate,height,target,gate))
    assert old_height['remaining_possible_h2_multiplicity']==3
    assert height['actual_h2_multiplicity']==4
    assert target['source_names'][-1]=='q7-theta24-30010-s1'
    report={
        'schema':'p06-grade10-h2-three-hook-supersession-rejection-v1',
        'passed':False,
        'status':'SUPERSEDED_INCOMPLETE_SOURCE_INVENTORY',
        'valid_three_source_arithmetic_submatrix':True,
        'valid_all_source_coefficient_inference':False,
        'reason':'The old h2 height receipt omitted the actual fourth h2 source, s-dressed q7 theta24 30010, because the archived generic formula double counted s dressing. A nonzero three-column minor does not force three coefficients to zero in a four-source family.',
        'old_three_source_gate_sha256':sha(OLD_GATE),
        'old_three_source_height_sha256':sha(OLD_HEIGHT),
        'corrected_four_source_gate_sha256':sha(CORRECTED_GATE),
        'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
            (OLD_HEIGHT,OLD_GATE,CORRECTED_HEIGHT,CORRECTED_TARGET,CORRECTED_GATE)},
        'scope':'Historical rejection and supersession only. The corrected four-source gate still requires independent source and target replay before promotion.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
