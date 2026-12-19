#!/usr/bin/env python3
"""Independent 11-source height inventory and reverse-minor rotor canaries."""
from __future__ import annotations

from hashlib import sha256
from pathlib import Path
import itertools
import json
import struct

import p06_grade10_q5_h2_independent_audit as reader

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-h4-inventory-rotor-independent-audit.json'

def sha(p):return sha256(p.read_bytes()).hexdigest()

def rotor_cell(formal,target_mask,reverse):
    outputs=[i for i in range(32) if target_mask>>i&1]
    assert len(outputs)==14
    value=0;choices=0
    for assignment in itertools.product(*(reverse[i] for i in outputs)):
        old=[i for i,c in assignment]
        if len(set(old))!=14:continue
        mask=sum(1<<i for i in old)
        v=formal.get(mask,0)
        if not v:continue
        s=-1 if sum(old[i]>old[j] for i in range(14) for j in range(i+1,14))&1 else 1
        for i,c in assignment:v*=c
        value+=s*v;choices+=1
    return value,choices

def main():
    inv_path=P06/'actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json'
    jets_path=P06/'actual-image-curvature-fourform-grade10-q4-h4-filtered-jets.json'
    old_path=P06/'actual-image-curvature-fourform-grade10-h4-candidate-inventory.json'
    a_path=P06/'actual-image-curvature-fourform-grade10-q4-theta18-20010-copies.json'
    b_path=P06/'actual-image-curvature-fourform-grade10-q4-theta18-30100-copies.json'
    b_audit_path=P06/'actual-image-curvature-fourform-grade10-q4-theta18-30100-source-independent-audit.json'
    options_path=P06/'actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin'
    paths=[inv_path,jets_path,old_path,a_path,b_path,b_audit_path,options_path]
    inv,jets,old,a,b,ba=[json.loads(p.read_text()) for p in paths[:-1]]
    assert all(x['passed'] for x in (inv,jets,old,a,b,ba))
    entries=inv['entries'];assert len(entries)==11 and inv['exact_actual_first_h4_source_multiplicity']==11
    assert sum(e['explicit_s_power']==0 for e in entries)==6
    assert sum(e['explicit_s_power']==1 for e in entries)==4
    assert sum(e['explicit_s_power']==2 for e in entries)==1
    assert all(e['height']==4 and e['split_payload_sha256']==sha(ROOT/e['split_payload'])
               for e in entries)
    assert [e['name'] for e in entries[:6]]==[e['name'] for e in jets['entries']]
    assert [e['split_payload_sha256'] for e in entries[:6]]==[e['split_payload_sha256'] for e in jets['entries']]
    packed=struct.unpack('<128i',options_path.read_bytes())
    reverse={i:[] for i in range(32)}
    for old_index in range(32):
        for j in range(2):
            out,c=packed[4*old_index+2*j:4*old_index+2*j+2]
            reverse[out].append((old_index,c))
    assert all(len(v)==2 for v in reverse.values())
    canaries=[]
    for entry in jets['entries']:
        formal_path=P06/f"actual-image-curvature-fourform-grade10-{entry['name']}-common-formal.bin"
        formal=reader.read(formal_path,b'P06F14I1')
        mask,expected=entry['first_cell']
        value,nonzero_assignments=rotor_cell(formal,mask,reverse)
        assert value%2==0 and value//2==expected
        payload_path=ROOT/entry['split_payload']
        split=reader.read(payload_path,b'P06H10J1')
        assert split[mask]==expected and len(split)==entry['split_h4_support']
        paths.extend((formal_path,payload_path))
        canaries.append({'name':entry['name'],'first_mask':mask,'first_value':value//2,
                         'nonzero_reverse_assignments':nonzero_assignments,
                         'split_support':len(split)})
        print(entry['name'],value//2,nonzero_assignments,flush=True)
    receipt={'schema':'p06-grade10-h4-inventory-rotor-independent-audit-v1',
             'passed':True,'actual_h4_source_count':11,
             'primitive_sources':6,'s_dressed_sources':4,'s2_dressed_sources':1,
             'primitive_first_cell_reverse_rotor_canaries':canaries,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'Exact source-height inventory and independent reverse-minor transpose rotor for one nonzero common-A-prime N4 coefficient of each primitive q4 line. Producer all-split hashes bound, but all-mask rotor and Fhat selector are not claimed.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))

if __name__=='__main__':main()
