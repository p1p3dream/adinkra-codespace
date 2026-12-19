#!/usr/bin/env python3
"""Preflight the complete grade-ten 38-column longitudinal payload inventory."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
FORMULA=P06/'actual-image-curvature-fourform-grade10-height-formula-v3.json'
OUT=P06/'actual-image-curvature-fourform-grade10-full38-payload-readiness-v2.json'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def names(row):
    q,t,ir,s,n=row['q'],row['theta'],row['irrep'],row['s_power'],row['multiplicity']
    if not s:
        if (q,t,ir)==(6,22,'40010'):return ['grade10-q6-theta22-40010-longitudinal.bin']
        if (q,t,ir)==(5,20,'30010'):return [f'grade10-q5-theta20-30010-copy{i}-longitudinal.bin' for i in (1,2)]
        if (q,t,ir)==(5,20,'40100'):return ['grade10-q5-theta20-40100-longitudinal.bin']
        if (q,t,ir)==(4,18,'20010'):return [f'grade10-q4-theta18-20010-copy{i}-longitudinal.bin' for i in (1,2,3,4)]
        if (q,t,ir)==(4,18,'30100'):return [f'grade10-q4-theta18-30100-copy{i}-longitudinal.bin' for i in (1,2)]
        if (q,t,ir)==(3,16,'10010'):return ['grade10-q3-theta16-10010-longitudinal.bin']
        if (q,t,ir)==(3,16,'20100'):return [f'grade10-q3-theta16-20100-copy{i}-longitudinal.bin' for i in (1,2,3)]
        if (q,t,ir)==(2,14,'00010'):return [f'grade10-q2-theta14-00010-copy{i}-longitudinal.bin' for i in (1,2)]
        if (q,t,ir)==(2,14,'10100'):return ['grade10-q2-theta14-10100-longitudinal.bin']
        if (q,t,ir)==(1,12,'00100'):return ['grade10-q1-theta12-00100-longitudinal.bin']
        raise AssertionError((q,t,ir,s))
    g,priorq=10+4*s,q-2*s
    if (g,priorq,t,ir)==(14,1,16,'00100'):
        return [f'grade14-q1-theta16-00100-copy{i}-longitudinal.bin' for i in (1,2)]
    if (g,priorq,t,ir)==(14,2,18,'00010'):
        return [f'grade14-q2-theta18-00010-copy{i}-longitudinal.bin' for i in (1,2)]
    if (g,priorq,t,ir)==(14,4,22,'20010'):
        return [f'grade14-q4-theta22-20010-copy{i}-longitudinal.bin' for i in (1,2,3)]
    if (g,priorq,t,ir)==(14,3,20,'20100'):
        return [f'grade14-q3-theta20-20100-copy{i}-longitudinal.bin' for i in (1,3)]
    if (g,priorq,t,ir)==(18,3,24,'20100'):
        return ['grade18-q3-20100-cyclic-gpu.bin']
    if (g,priorq,t,ir)==(18,4,26,'20010'):
        return ['grade18-q4-theta26-20010-cyclic-gpu.bin']
    if (g,priorq,t,ir)==(22,1,24,'00100'):
        return ['grade22-q1-theta24-longitudinal.bin']
    if (g,priorq,t,ir) in ((22,2,26,'00010'),(26,1,28,'00100'),(26,2,30,'00010')):
        return [f'grade{g}-q{priorq}-theta{t}-{ir}-geometric-longitudinal.bin']
    return [f'grade{g}-q{priorq}-theta{t}-{ir}-longitudinal.bin']*n


def main()->None:
    x=json.loads(FORMULA.read_text());assert x['passed'] and x['source_dimension']==38
    entries=[]
    for row in x['rows']:
        candidates=names(row)
        assert len(candidates)==row['multiplicity'],(row,candidates)
        for copy,name in enumerate(candidates,1):
            path=P06/('actual-image-curvature-fourform-'+name)
            entry={'q':row['q'],'theta':row['theta'],'spin11_type':row['irrep'],
                   's_power':row['s_power'],'first_height':row['corrected_generic_first_height'],
                   'copy':copy,'expected_payload':str(path.relative_to(ROOT)),
                   'formal_degree':32-row['theta'],'exists':path.exists()}
            if path.exists():
                blob=path.read_bytes();assert blob[:8]==b'P06PSGH1',(path,blob[:8])
                count=struct.unpack_from('<I',blob,8)[0]
                assert len(blob)==12+12*count
                entry.update({'payload_sha256':sha(path),'terms':count,'bytes':len(blob)})
            entries.append(entry)
    assert len(entries)==38
    ready=[e for e in entries if e['exists']]
    missing=[e for e in entries if not e['exists']]
    report={'schema':'p06-grade10-full38-payload-readiness-v2','passed':True,
            'complete_abstract_source_dimension':38,'payloads_present':len(ready),
            'payloads_missing':len(missing),'present_payload_bytes':sum(e['bytes'] for e in ready),
            'entries':entries,'missing_entries':missing,
            'input_sha256':{str(FORMULA.relative_to(ROOT)):sha(FORMULA)},
            'scope':'Payload readiness only. No full38 GPU launch or C_sigma rank. Existing payloads require source-normalization and field-provenance audit before final join.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(ready),len(missing))


if __name__=='__main__':main()
