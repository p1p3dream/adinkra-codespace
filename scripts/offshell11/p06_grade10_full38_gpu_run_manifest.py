#!/usr/bin/env python3
"""Prepare one-record mutants and exact ordered input hashes for full38 GPU work."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
SOURCE=P06/'actual-image-curvature-fourform-grade10-full38-source-manifest.json'
READY=P06/'actual-image-curvature-fourform-grade10-full38-payload-readiness-v2.json'
BOUND=P06/'actual-image-curvature-fourform-grade10-full38-i64-preflight.json'
CUDA=ROOT/'cuda/p06_curvature_fourform_longitudinal_membership_grade10_v1.cu'
RUN=P06/'curvature-fourform-grade10-full38-stream-v1'
OUT=P06/'actual-image-curvature-fourform-grade10-full38-gpu-run-manifest-v2.json'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    sources=json.loads(SOURCE.read_text());ready=json.loads(READY.read_text());bound=json.loads(BOUND.read_text())
    assert all(x['passed'] for x in (sources,ready,bound))
    assert len(sources['ordered_columns'])==38
    mutants=RUN/'mutants-v2';mutants.mkdir(parents=True,exist_ok=True)
    entries=[]
    for i,item in enumerate(sources['ordered_columns']):
        path=ROOT/item['payload'];blob=bytearray(path.read_bytes())
        assert sha(path)==item['payload_sha256'] and blob[:8]==b'P06PSGH1'
        count=struct.unpack_from('<I',blob,8)[0]
        assert count==item['terms'] and len(blob)==12+12*count
        mask,value=struct.unpack_from('<Iq',blob,12)
        mutant_value=value+(1 if value>0 else -1)
        struct.pack_into('<q',blob,16,mutant_value)
        mutant=mutants/f'column{i:02d}-first-record-away-from-zero.bin';mutant.write_bytes(blob)
        entries.append({'index':i,'name':item['name'],'formal_degree':item['formal_degree'],
                        'payload':item['payload'],'payload_sha256':item['payload_sha256'],
                        'mutant':str(mutant.relative_to(ROOT)),'mutant_sha256':sha(mutant),
                        'mutated_first_record':{'mask':mask,'original_value':value,'mutant_value':mutant_value}})
    report={'schema':'p06-grade10-full38-gpu-run-manifest-v2','passed':True,
            'ordered_columns':entries,'columns':38,'mode_names':['normal','replay','memcheck','synccheck'],
            'source_abs_cap':20000000,'source_grade_executables':[2,4,6,8,10,12,14,16,18,20],
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,READY,BOUND,CUDA)},
            'scope':'Ordered full38 normalized-nonnull GPU stream input and one-record mutation manifest. No GPU result, rank, or selector claim.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
