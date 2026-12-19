#!/usr/bin/env python3
"""Corrected grade10 first-height-four candidate inventory."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
HOM=P06/'actual-image-curvature-fourform-grade10-regular-hom-inventory.json'
LOW=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-v2.json'
G14=P06/'actual-image-curvature-fourform-grade14-source-height-inventory.json'
G18_GEO=P06/'actual-image-curvature-fourform-grade18-geometric-common-parameter-jets.json'
G18_HOOK=P06/'actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json'
OUT=P06/'actual-image-curvature-fourform-grade10-h4-candidate-inventory.json'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def bound(q:int,theta:int)->int:
    d=32-theta;offset=q-1-d//2;n=max(0,-offset)
    if (n+offset)%2:n+=1
    return 2*n+offset


def main()->None:
    hom,low,g14,g18geo,g18hook=[json.loads(p.read_text()) for p in
        (HOM,LOW,G14,G18_GEO,G18_HOOK)]
    assert all(x['passed'] for x in (hom,low,g14,g18geo,g18hook))
    assert hom['source_dimension']==38 and low['actual_h0_multiplicity']==1 and low['actual_h2_multiplicity']==4
    rows=[]
    for row in hom['complete_irrep_rows']:
        q,s,theta,label=(row[k] for k in ('momentum_degree','s_power','theta','irrep'))
        raw=bound(q,theta)
        if raw>4:continue
        key=(q,s,label);known=None;reason=''
        if s==0:
            known=raw if raw<=2 else None
            reason='primitive source: h4 bound requires typed radical jet' if known is None else 'typed h0/h2 source'
        elif key==(4,1,'00010') or key==(4,1,'10100'):
            known=8;reason='grade14 q2 theta18 h6 plus s shift2'
        elif key==(5,1,'20100'):
            known=6;reason='grade14 q3 theta20 h4 plus s shift2'
        elif key==(5,2,'00100'):
            known=10;reason='grade18 q1 theta20 h6 plus s^2 shift4'
        elif key==(6,1,'20010') or key==(6,1,'30100'):
            known=4;reason='grade14 q4 theta22 h2 plus s shift2'
        elif key==(6,2,'00010'):
            known=8;reason='grade18 q2 theta22 h4 plus s^2 shift4'
        elif key==(7,1,'30010'):
            known=2;reason='grade14 q5 theta24 h0 plus s shift2'
        elif key==(7,2,'20100'):
            known=6;reason='grade18 q3 theta24 h2 plus s^2 shift4'
        elif key==(8,2,'20010'):
            known=4;reason='grade18 q4 theta26 h0 plus s^2 shift4'
        elif s>=3:
            known=2*s;reason='regular explicit s-dressing floor, at least h6'
        else:raise AssertionError(key)
        assert known is None or known>=raw
        rows.append({'q':q,'theta':theta,'irrep':label,'s_power':s,
                     'multiplicity':row['hom_multiplicity'],
                     'corrected_generic_bound':raw,
                     'actual_first_height_if_known':known,
                     'h4_possible':known==4 or (known is None and raw==4),
                     'reason':reason})
    possible=[r for r in rows if r['h4_possible']]
    assert [(r['q'],r['irrep'],r['s_power'],r['multiplicity']) for r in possible]==[
        (4,'20010',0,4),(4,'30100',0,2),(6,'20010',1,3),
        (6,'30100',1,1),(8,'20010',2,1)]
    assert sum(r['multiplicity'] for r in possible)==11
    assert sum(r['multiplicity'] for r in possible if r['actual_first_height_if_known']==4)==5
    assert 'q4-theta22-20010-copy1' in g14['by_first_height_lower_bound']['2']
    assert next(r for r in g18geo['rows'] if r['name']=='q4-theta26-00010')['lowest_h']==4
    assert min(b['height'] for b in next(e for e in g18hook['entries'] if e['label']=='q4-20010')['blocks'])==0
    report={
        'schema':'p06-grade10-h4-candidate-inventory-v1','passed':True,
        'full_abstract_source_dimension':38,
        'h0_and_h2_already_typed_multiplicities':[1,4],
        'corrected_raw_bound_at_most_h4_rows':rows,
        'possible_h4_multiplicity_upper_bound':11,
        'known_actual_h4_s_dressed_multiplicity':5,
        'primitive_q4_theta18_multiplicity_pending_jet':6,
        'possible_h4_groups':possible,
        'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
            (HOM,LOW,G14,G18_GEO,G18_HOOK)},
        'scope':'Source-height planning upper bound only. Six primitive q4 theta18 channels need typed Clebsch and actual N4 jets; no C_sigma, Fhat or selector claim.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(rows),sum(r['multiplicity'] for r in possible))


if __name__=='__main__':main()
