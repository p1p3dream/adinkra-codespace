#!/usr/bin/env python3
"""Typed final six grade12 regular-G4 source streams."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade12-final6-hook-manifest.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    sources=[
        ('q4-theta20-20010-copy1',12,'actual-image-curvature-fourform-grade12-q4-theta20-20010-copies.json',1),
        ('q4-theta20-20010-copy2',12,'actual-image-curvature-fourform-grade12-q4-theta20-20010-copies.json',2),
        ('q4-theta20-20010-copy3',12,'actual-image-curvature-fourform-grade12-q4-theta20-20010-copies.json',3),
        ('q5-theta22-30010-copy1',10,'actual-image-curvature-fourform-grade12-q5-theta22-30010-copies.json',1),
        ('q5-theta22-30010-copy2',10,'actual-image-curvature-fourform-grade12-q5-theta22-30010-copies.json',2),
        ('q5-theta22-40100',10,'actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-longitudinal.json',None),
    ]
    entries=[]
    for name,degree,receipt_name,copy in sources:
        receipt_path=P06/receipt_name
        receipt=json.loads(receipt_path.read_text())
        assert receipt['passed']
        record=receipt if copy is None else next(e for e in receipt['entries'] if e['copy']==copy)
        payload=ROOT/record['payload']
        assert sha(payload)==record['payload_sha256']
        blob=payload.read_bytes()
        assert blob[:8]==b'P06PSGH1'
        count=struct.unpack_from('<I',blob,8)[0]
        assert len(blob)==12+12*count
        pairs=[struct.unpack_from('<Iq',blob,12+12*i) for i in range(count)]
        assert pairs==sorted(pairs)
        assert all(mask.bit_count()==degree for mask,_ in pairs)
        mutant=payload.with_name(payload.stem+'-mutant.bin')
        changed=bytearray(blob)
        first_mask,first_value=pairs[0]
        struct.pack_into('<q',changed,16,first_value+1)
        mutant.write_bytes(changed)
        assert mutant.read_bytes()[24:]==blob[24:]
        entries.append({'name':name,'formal_degree':degree,'terms':count,
                        'payload':str(payload.relative_to(ROOT)),'payload_sha256':sha(payload),
                        'mutant':str(mutant.relative_to(ROOT)),'mutant_sha256':sha(mutant),
                        'first_record':[first_mask,first_value],
                        'source_receipt':str(receipt_path.relative_to(ROOT)),
                        'source_receipt_sha256':sha(receipt_path)})
    inventory=P06/'actual-image-curvature-fourform-grade12-regular-hom-inventory.json'
    partial=P06/'actual-image-curvature-fourform-grade12-partial23-stream-rank.json'
    report={'schema':'p06-grade12-final6-hook-manifest-v1','passed':True,
            'complete_regular_source_dimension':29,'prior_typed_columns':23,
            'new_typed_hook_columns':entries,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (inventory,partial)},
            'scope':'Six remaining typed nongeometric payloads for complete grade12 normalized-nonnull source screening. No selector or physical-null claim.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),[(e['name'],e['terms']) for e in entries])


if __name__=='__main__':main()
