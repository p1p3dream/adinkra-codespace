#!/usr/bin/env python3
"""Seal 38 typed cyclic sources and their exact grade-ten s-dressing."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_grade12_cyclic_generic import to_cuda
from p06_grade16_aux_hook_independent_audit import reconstruct

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
READY=P06/'actual-image-curvature-fourform-grade10-full38-payload-readiness-v2.json'
BOUND=P06/'actual-image-curvature-fourform-grade10-full38-i64-preflight.json'
FORMULA=P06/'actual-image-curvature-fourform-grade10-height-formula-v3-independent-audit.json'
CUDA=ROOT/'cuda/p06_curvature_fourform_longitudinal_membership_grade10_v1.cu'
SOURCES=[
 'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-independent-audit.json',
 'actual-image-curvature-fourform-grade10-q5-theta20-30010-source-independent-audit.json',
 'actual-image-curvature-fourform-grade10-q5-theta20-40100-source-independent-audit.json',
 'actual-image-curvature-fourform-grade10-q4-theta18-20010-source-independent-audit.json',
 'actual-image-curvature-fourform-grade10-q4-theta18-30100-source-independent-audit.json',
 'actual-image-curvature-fourform-grade10-q3-theta16-source-independent-audit-v1.json',
 'actual-image-curvature-fourform-grade10-q2-theta14-source-independent-audit-v1.json',
 'actual-image-curvature-fourform-grade10-q1-theta12-00100-source-independent-audit-v1.json',
 'actual-image-curvature-fourform-grade14-full20-independent-audit.json',
 'actual-image-curvature-fourform-grade18-hook-regular-field-independent-audit.json',
 'actual-image-curvature-fourform-grade14-geometric-cyclic-independent-audit.json',
 'actual-image-curvature-fourform-grade10-high-geometric-source-aliases.json',
]
OUT=P06/'actual-image-curvature-fourform-grade10-full38-source-manifest.json'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def payload(path:Path)->dict[int,int]:
    b=path.read_bytes();assert b[:8]==b'P06PSGH1'
    n=struct.unpack_from('<I',b,8)[0];assert len(b)==12+12*n
    return dict(struct.unpack_from('<Iq',b,12+12*i) for i in range(n))


def main()->None:
    paths=[READY,BOUND,FORMULA,CUDA]+[P06/name for name in SOURCES]
    ready,bound,formula=[json.loads(p.read_text()) for p in paths[:3]]
    assert all(x['passed'] for x in (ready,bound,formula))
    assert all(json.loads(p.read_text())['passed'] for p in paths[4:])
    assert ready['payloads_present']==38 and not ready['missing_entries']
    assert bound['source_count']==38 and bound['max_membership_i64_bound']<(1<<63)
    assert formula['source_dimension']==38
    assert b'#define PBW_MAX_SOURCE_ABS 20000000' in CUDA.read_bytes()
    entries=[]
    for e in ready['entries']:
        p=ROOT/e['expected_payload'];source=payload(p)
        assert len(source)==e['terms'] and sha(p)==e['payload_sha256']
        positive=reconstruct(source,e['theta'],-1)
        restored,phase=to_cuda(positive,e['theta'])
        assert phase==[-1] and restored==source
        entries.append({'name':f"q{e['q']}-theta{e['theta']}-{e['spin11_type']}-s{e['s_power']}-copy{e['copy']}",
                        'q':e['q'],'theta_degree':e['theta'],'spin11_type':e['spin11_type'],
                        's_power':e['s_power'],'first_height':e['first_height'],
                        'formal_degree':e['formal_degree'],'cyclic_phase':-1,
                        'terms':e['terms'],'payload':e['expected_payload'],
                        'payload_sha256':e['payload_sha256']})
    assert len(entries)==38 and len({e['name'] for e in entries})==38
    report={'schema':'p06-grade10-full38-source-manifest-v1','passed':True,
            'complete_strict_regular_source_dimension':38,
            'ordered_columns':entries,'cyclic_phase_all':-1,
            'max_payload_terms':max(e['terms'] for e in entries),
            'max_theta_map_abs':bound['max_theta_map_source_abs'],
            'max_membership_i64_absolute_sum_bound':bound['max_membership_i64_bound'],
            'required_cuda_source_abs_cap':20000000,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
            'scope':'Complete 38-channel homogeneous grade-ten strict regular-G4 nonnull longitudinal source manifest, with exact cyclic phase and s dressing. GPU C_sigma/Fhat rows and physical-null selector remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(entries))


if __name__=='__main__':main()
