#!/usr/bin/env python3
"""Correct the grade10 s-dressing height bound through first height two."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
HOM=P06/'actual-image-curvature-fourform-grade10-regular-hom-inventory.json'
GENERIC=P06/'actual-image-curvature-fourform-grade10-height-formula-correction-independent-audit.json'
G14=P06/'actual-image-curvature-fourform-grade14-source-height-inventory.json'
G14_JETS=P06/'actual-image-curvature-fourform-grade14-first-hook-common-jets.json'
G18_GEO=P06/'actual-image-curvature-fourform-grade18-geometric-common-parameter-jets.json'
G18_HOOK=P06/'actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json'
H0=P06/'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-filtered-jet.json'
H2=P06/'actual-image-curvature-fourform-grade10-q5-h2-filtered-jets.json'
OUT=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-v2.json'


def sha(path:Path)->str:return hashlib.sha256(path.read_bytes()).hexdigest()


def bound(q:int,theta:int)->int:
    d=32-theta
    offset=q-1-d//2
    n=max(0,-offset)
    if (n+offset)%2:n+=1
    return 2*n+offset


def main()->None:
    hom,generic,g14,g14jets,g18geo,g18hook,h0,h2=[json.loads(p.read_text())
        for p in (HOM,GENERIC,G14,G14_JETS,G18_GEO,G18_HOOK,H0,H2)]
    assert all(x['passed'] for x in (hom,generic,g14,g14jets,g18geo,g18hook,h0,h2))
    assert hom['source_dimension']==38
    candidates=[]
    for row in hom['complete_irrep_rows']:
        q,s,theta,label=(row[k] for k in ('momentum_degree','s_power','theta','irrep'))
        raw=bound(q,theta)
        if raw>2:continue
        key=(q,s,label)
        actual=None;source=''
        if s==0:
            actual=raw;source='primitive grade10 exact first source jet'
        elif key==(5,1,'20100'):
            assert 'q3-theta20-20100-copy1' in g14['by_first_height_lower_bound']['4']
            actual=6;source='grade14 q3 theta20 first h4, then s dressing +2'
        elif key==(6,1,'20010') or key==(6,1,'30100'):
            matches=[e for e in g14jets['entries'] if
                     e['name'].startswith('q4-theta22-20010-copy') or
                     e['name']=='q4-theta22-30100']
            assert len(matches)==4 and all(e['lowest_height']==2 for e in matches)
            actual=4;source='grade14 q4 theta22 first N2/h2, then s dressing +2'
        elif key==(7,1,'30010'):
            assert g14jets['entries'][0]['name']=='q5-theta24-30010'
            assert g14jets['entries'][0]['lowest_height']==0
            actual=2;source='grade14 q5 theta24 first N0/h0, then s dressing +2'
        elif key==(5,2,'00100'):
            assert next(r for r in g18geo['rows'] if r['name']=='q1-theta20-00100')['lowest_h']==6
            actual=10;source='grade18 q1 theta20 first h6, then s^2 dressing +4'
        elif key==(6,2,'00010'):
            assert next(r for r in g18geo['rows'] if r['name']=='q2-theta22-00010')['lowest_h']==4
            actual=8;source='grade18 q2 theta22 first h4, then s^2 dressing +4'
        elif key==(7,2,'20100'):
            hook=next(e for e in g18hook['entries'] if e['label']=='q3-20100')
            assert min(b['height'] for b in hook['blocks'])==2
            actual=6;source='grade18 q3 theta24 first h2, then s^2 dressing +4'
        elif s>=3:
            actual=2*s;source='regular s^s dressing floor, sufficient to exclude h0/h2'
        else:
            raise AssertionError(key)
        assert actual>=raw and actual%2==0
        candidates.append({'q':q,'s_power':s,'theta':theta,'irrep':label,
                           'multiplicity':row['hom_multiplicity'],
                           'corrected_generic_bound':raw,
                           'actual_first_height_or_rigorous_floor':actual,
                           'floor_only':s>=3,'source':source})
    assert sum(c['multiplicity'] for c in candidates if c['actual_first_height_or_rigorous_floor']==0)==1
    h2cand=[c for c in candidates if c['actual_first_height_or_rigorous_floor']==2]
    assert [(c['q'],c['s_power'],c['irrep'],c['multiplicity']) for c in h2cand]==[
        (5,0,'30010',2),(5,0,'40100',1),(7,1,'30010',1)]
    assert len(h2['entries'])==3 and h0['first_height']==0
    report={
        'schema':'p06-grade10-h0-h2-exact-height-correction-v2',
        'passed':True,
        'supersedes_inference_from':str(HOM.relative_to(ROOT)),
        'error':'Archived first_height_lower_bound adds 2*s_power after q already includes the same s dressing. Its Hom count38 remains valid, but its low-height exclusions do not.',
        'corrected_formula':'For q and theta fixed, ord_s=(q-1+N-(32-theta)/2)/2 and h=N+2ord_s; do not add 2*s_power again. Alternatively transport a primitive grade(10+4s) source jet and shift its actual first height by 2s.',
        'corrected_generic_candidates_at_h0_or_h2':candidates,
        'actual_h0_multiplicity':1,
        'actual_h0_channel':'q6 theta22 40010 primitive',
        'actual_h2_multiplicity':4,
        'actual_h2_channels':h2cand,
        'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
            (HOM,GENERIC,G14,G14_JETS,G18_GEO,G18_HOOK,H0,H2)},
        'scope':'Corrected first-height completeness only through h2 for the full38 abstract regular-G4 channels. It does not determine C_sigma, Fhat, selector correction or later heights.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),report['actual_h0_multiplicity'],report['actual_h2_multiplicity'])


if __name__=='__main__':main()
