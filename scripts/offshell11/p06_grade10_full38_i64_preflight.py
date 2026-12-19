#!/usr/bin/env python3
"""Certify a conservative exact absolute-sum i64 bound for all 38 sources."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
READY=P06/'actual-image-curvature-fourform-grade10-full38-payload-readiness-v2.json'
OUT=P06/'actual-image-curvature-fourform-grade10-full38-i64-preflight.json'
MAX_BLOCK=222
MEMBERSHIP_FACTOR=14400
IMAGE_FACTOR=4620
LIMIT=(1<<63)-1


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    manifest=json.loads(READY.read_text())
    assert manifest['passed'] and manifest['payloads_present']==38 and not manifest['payloads_missing']
    rows=[]
    for entry in manifest['entries']:
        p=ROOT/entry['expected_payload'];blob=p.read_bytes()
        assert sha(p)==entry['payload_sha256'] and blob[:8]==b'P06PSGH1'
        count=struct.unpack_from('<I',blob,8)[0]
        assert count==entry['terms'] and count<=500000
        degree=entry['formal_degree']
        absolute_sum=0;max_abs_source=0;max_abs_prewick=0
        previous=-1
        for i in range(count):
            mask,value=struct.unpack_from('<Iq',blob,12+12*i)
            assert mask>previous and mask.bit_count()==degree and value
            previous=mask
            max_abs_source=max(max_abs_source,abs(value))
            metric=1
            for bit in range(32):
                if mask>>bit&1:metric*=fock.metric(bit if bit<16 else 31-bit)
            transformed=value*metric
            max_abs_prewick=max(max_abs_prewick,abs(transformed))
            term=fock.terms([(fock.bitreverse32(mask),transformed)])[0]
            absolute_sum+=abs(term[3])
        assert absolute_sum*MEMBERSHIP_FACTOR*MAX_BLOCK<LIMIT,(p,absolute_sum)
        rows.append({'payload':entry['expected_payload'],'source_terms':count,
                     'formal_degree':degree,'source_max_abs':max_abs_source,
                     'theta_map_max_abs':max_abs_prewick,
                     'absolute_wick_term_sum':absolute_sum,
                     'image_i64_bound':absolute_sum*IMAGE_FACTOR*MAX_BLOCK,
                     'membership_i64_bound':absolute_sum*MEMBERSHIP_FACTOR*MAX_BLOCK})
    report={'schema':'p06-grade10-full38-i64-preflight-v1','passed':True,
            'source_count':len(rows),'max_block':MAX_BLOCK,
            'max_block_provenance':'All prior longitudinal P06 CUDA target-key reports use the same complete 65536-state target block list and certify maximum block 222; source grade does not enter target-key construction.',
            'absolute_sum_argument':'Each exact H cell is a signed subset sum of transformed PBW Wick terms, so |H_cell| <= sum |term_scale|. The CUDA image and membership accumulation use at most 4620 or 14400 times the maximum target block.',
            'max_membership_i64_bound':max(r['membership_i64_bound'] for r in rows),
            'max_theta_map_source_abs':max(r['theta_map_max_abs'] for r in rows),
            'legacy_cuda_source_cap_1000000_sufficient':all(r['theta_map_max_abs']<=1000000 for r in rows),
            'i64_limit':LIMIT,'entries':rows,
            'input_sha256':{str(READY.relative_to(ROOT)):sha(READY)},
            'scope':'Exact conservative prelaunch i64 arithmetic and 500000-term input cap for 38 typed payloads. Source field normalization, four-mode GPU stream, C_sigma rank and selector are separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),report['max_membership_i64_bound'])


if __name__=='__main__':main()
