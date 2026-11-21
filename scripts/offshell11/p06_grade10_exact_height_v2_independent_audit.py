#!/usr/bin/env python3
"""Independent complete low-height census for the grade-ten regular family."""
from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    names=['actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-v2.json',
           'actual-image-curvature-fourform-grade10-regular-hom-inventory.json',
           'actual-image-curvature-fourform-grade14-source-height-inventory.json',
           'actual-image-curvature-fourform-grade14-first-hook-common-jets.json',
           'actual-image-curvature-fourform-grade18-geometric-common-parameter-jets.json',
           'actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json',
           'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-independent-audit.json',
           'actual-image-curvature-fourform-grade10-q5-h2-independent-audit.json']
    paths=[P06/n for n in names]
    primary,hom,g14,j14,g18,h18,h0,h2=[json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (primary,hom,g14,j14,g18,h18,h0,h2))
    expected={
        (5,0,'30010'):(2,2),(5,0,'40100'):(2,1),
        (5,1,'20100'):(6,2),(5,2,'00100'):(10,1),
        (6,0,'40010'):(0,1),(6,1,'20010'):(4,3),
        (6,1,'30100'):(4,1),(6,2,'00010'):(8,1),
        (7,1,'30010'):(2,1),(7,2,'20100'):(6,1),
        (7,3,'00100'):(6,1),
    }
    assert len(expected)==11
    seen={}
    for row in hom['complete_irrep_rows']:
        q,s,theta,label=(row[k] for k in ('momentum_degree','s_power','theta','irrep'))
        d=32-theta;offset=q-1-d//2
        n=max(0,-offset);n+=(n+offset)&1
        bound=2*n+offset
        assert bound==row['first_height_lower_bound']-2*s
        if bound<=2:
            key=(q,s,label)
            assert key in expected and key not in seen
            seen[key]=row['hom_multiplicity']
    assert seen=={k:v[1] for k,v in expected.items()}
    actual={}
    actual[5,0,'30010']=actual[5,0,'40100']=2
    actual[6,0,'40010']=h0['unique_h0']['first_height_lower_bound']
    assert actual[6,0,'40010']==0
    assert len(h2['entries'])==3 and all(e['split_h2_support']>0 for e in h2['entries'])
    rows=j14['entries']
    q4=[r for r in rows if r['name'].startswith('q4-theta22-20010-copy')]
    assert len(q4)==3 and all(r['lowest_height']==2 for r in q4)
    q4b=next(r for r in rows if r['name']=='q4-theta22-30100')
    assert q4b['lowest_height']==2
    actual[6,1,'20010']=actual[6,1,'30100']=4
    q5=next(r for r in rows if r['name']=='q5-theta24-30010')
    assert q5['lowest_height']==0
    actual[7,1,'30010']=2
    assert 'q3-theta20-20100-copy1' in g14['by_first_height_lower_bound']['4']
    actual[5,1,'20100']=6
    assert next(r for r in g18['rows'] if r['name']=='q1-theta20-00100')['lowest_h']==6
    actual[5,2,'00100']=10
    assert next(r for r in g18['rows'] if r['name']=='q2-theta22-00010')['lowest_h']==4
    actual[6,2,'00010']=8
    hook=next(r for r in h18['entries'] if r['label']=='q3-20100')
    assert min(b['height'] for b in hook['blocks'])==2
    actual[7,2,'20100']=6
    actual[7,3,'00100']=6  # Rigorous s^3 floor, not exact first jet.
    assert all(actual[k]==v[0] for k,v in expected.items())
    assert [sum(v[1] for k,v in expected.items() if actual[k]==h) for h in (0,2)]==[1,4]
    assert [(x['q'],x['s_power'],x['irrep'],x['multiplicity'],x['actual_first_height_or_rigorous_floor'])
            for x in primary['corrected_generic_candidates_at_h0_or_h2']]==[
        (k[0],k[1],k[2],v[1],v[0]) for k,v in expected.items()]
    receipt={'schema':'p06-grade10-h0-h2-exact-height-independent-audit-v1','passed':True,
             'complete_hom_dimension':38,'corrected_generic_candidate_rows':11,
             'actual_h0_multiplicity':1,'actual_h2_multiplicity':4,
             'q6_s_dressed_candidate_heights':{'20010_s1':4,'30100_s1':4,'00010_s2':8},
             'fourth_h2_channel':'q7 theta24 30010 s1',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'Corrected generic formula plus explicit first-jet/rigorous-floor bindings for all eleven potentially h0/h2 source rows of the complete38-channel family. Restores uniqueness of primitive q6 40010 at h0; h2 has four, not three, channels. Does not determine target rank or C_sigma.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))

if __name__=='__main__':main()
