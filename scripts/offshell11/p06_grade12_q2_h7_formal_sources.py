#!/usr/bin/env python3
"""Formal common-parameter q2 sources for dual h7 target evaluation."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
COPIES=P06/'actual-image-curvature-fourform-grade12-q2-theta16-00010-copies.json'
HOOK=P06/'actual-image-curvature-fourform-grade12-q2-theta16-10100-hook.json'
AUDIT=P06/'actual-image-curvature-fourform-grade12-q1-q2-cyclic-independent-audit.json'
HOOK_AUDIT=P06/'actual-image-curvature-fourform-grade12-q2-theta16-10100-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade12-q2-h7-formal-sources.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path:Path)->dict[int,int]:
    b=path.read_bytes();assert b[:8]==b'P06PSGH1'
    n=struct.unpack_from('<I',b,8)[0];assert len(b)==12+12*n
    return dict(struct.unpack_from('<Iq',b,12+12*i) for i in range(n))


def write(path:Path,state:dict[int,int])->None:
    path.write_bytes(b'P06F14I1'+struct.pack('<I',len(state))+
                     b''.join(struct.pack('<Iq',m,v) for m,v in sorted(state.items())))


def main()->None:
    copies=json.loads(COPIES.read_text());hook=json.loads(HOOK.read_text())
    audit=json.loads(AUDIT.read_text());hook_audit=json.loads(HOOK_AUDIT.read_text())
    assert all(x['passed'] for x in (copies,hook,audit,hook_audit))
    source_specs=[('q2-theta16-00010-extra',next(e for e in copies['entries'] if e['copy']==1)['payload']),
                  ('q2-theta16-10100',hook['payload'])]
    entries=[]
    for name,payload_name in source_specs:
        payload=ROOT/payload_name
        positive=reconstruct(read(payload),16,-1)
        for root in (2,1,0):positive=source_step(positive,root,False)
        assert positive
        formal=formal_from_theta(positive,16)
        assert len(formal)==len(positive) and all(m.bit_count()==16 for m in formal)
        path=P06/f'actual-image-curvature-fourform-grade12-{name}-common-formal.bin'
        write(path,formal)
        entries.append({'name':name,'theta_degree':16,'formal_degree':16,
                        'momentum_degree':2,'first_radical_degree':7,'s_order':0,
                        'first_height':7,'positive_D5_lowered_support':len(positive),
                        'formal_support':len(formal),'formal_payload':str(path.relative_to(ROOT)),
                        'formal_payload_sha256':sha(path),'source_payload_sha256':sha(payload)})
        print(name,len(formal),flush=True)
    report={'schema':'p06-grade12-q2-h7-formal-sources-v1','passed':True,
            'common_parameter':"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
            'entries':entries,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (COPIES,HOOK,AUDIT,HOOK_AUDIT)},
            'scope':'Two nongeometric q2 formal degree16 sources on the physical84 B descendant. Selected h7 rows must apply inverse Spin rotor, N7 projection, forward rotor and /2 common-parameter normalization; no full split jets or selector inference.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
