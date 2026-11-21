#!/usr/bin/env python3
"""Exact N0 correction on grade12 h7 charge-one output canary."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade16_q4_h1_independent_audit as q4
import p06_grade24_h3_f1_probe as fock
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
SOURCE=q4.N0
OUT=P06/'actual-image-curvature-fourform-grade12-h7-full-output-n0-row0-second-preflight.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    source=json.loads(SOURCE.read_text());assert source['passed'] and len(source['entries'])==2
    rotor=rotor_api.load_h();_,join=join_api.read_join()
    pbw=fock.load_pbw();inverse={state:i for i,state in enumerate(pbw[0])}
    rows=[]
    for inp,out in ((0,296),):
        sectors=[]
        for entry in source['entries']:
            ket=q4.native_operator(entry['typed_free_records'],inp,rotor,join)
            value=q4.f_row(ket,out,rotor,pbw,inverse)
            sectors.append({'sector':entry['sector'],'split_ket_support':len(ket),'Fhat_row':[str(x) for x in value]})
        rows.append({'unit_input_output':[inp,out],'sectors':sectors})
    result={'schema':'p06-grade12-h7-full-output-n0-row0-second-preflight-v1','passed':True,
            'rows':rows,'scope':'Complete two-line ambient N0 highest correction Fhat row on literal input0 to output32771. Higher N and full selector remain separate.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,fock.PBW,join_api.JOIN)}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))

if __name__=='__main__':main()
