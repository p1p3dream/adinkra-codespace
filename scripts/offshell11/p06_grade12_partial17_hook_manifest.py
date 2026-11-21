#!/usr/bin/env python3
"""Typed eight-hook GPU calibration within the 29-channel grade12 family."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade12-partial17-hook-manifest.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    source_names=[
        ('q1-theta14-00100-extra',18,'actual-image-curvature-fourform-grade12-q1-theta14-00100-copies.json',1),
        ('q2-theta16-00010-extra',16,'actual-image-curvature-fourform-grade12-q2-theta16-00010-copies.json',1),
        ('q2-theta16-10100',16,'actual-image-curvature-fourform-grade12-q2-theta16-10100-hook.json',None),
        ('q3-theta18-10010',14,'actual-image-curvature-fourform-grade12-q3-theta18-10010-hook.json',None),
        ('q3-theta18-20100-copy1',14,'actual-image-curvature-fourform-grade12-q3-theta18-20100-copies.json',1),
        ('q3-theta18-20100-copy2',14,'actual-image-curvature-fourform-grade12-q3-theta18-20100-copies.json',2),
        ('q3-theta18-20100-copy3',14,'actual-image-curvature-fourform-grade12-q3-theta18-20100-copies.json',3),
        ('q4-theta20-30100',12,'actual-image-curvature-fourform-grade12-q4-theta20-30100-aux-source.json',None),
    ]
    entries=[]
    for name,degree,receipt_name,copy in source_names:
        receipt_path=P06/receipt_name
        receipt=json.loads(receipt_path.read_text())
        assert receipt['passed']
        record=receipt if copy is None else next(x for x in receipt['entries'] if x['copy']==copy)
        path=ROOT/record['payload']
        assert sha(path)==record['payload_sha256']
        blob=path.read_bytes()
        assert blob[:8]==b'P06PSGH1'
        count=struct.unpack_from('<I',blob,8)[0]
        assert len(blob)==12+12*count
        pairs=[struct.unpack_from('<Iq',blob,12+12*i) for i in range(count)]
        assert pairs==sorted(pairs) and all(mask.bit_count()==degree for mask,_ in pairs)
        assert all(-(1<<63)<=value<(1<<63) for _,value in pairs)
        mutation=path.with_name(path.stem+'-mutant.bin')
        mutant=bytearray(blob)
        first_mask,first_value=pairs[0]
        struct.pack_into('<q',mutant,16,first_value+1)
        mutation.write_bytes(mutant)
        assert mutation.read_bytes()[24:]==blob[24:]
        entries.append({'name':name,'formal_degree':degree,'terms':count,
                        'payload':str(path.relative_to(ROOT)),'payload_sha256':sha(path),
                        'mutant':str(mutation.relative_to(ROOT)),'mutant_sha256':sha(mutation),
                        'first_record':[first_mask,first_value],
                        'source_receipt':str(receipt_path.relative_to(ROOT)),
                        'source_receipt_sha256':sha(receipt_path)})
    assert len(entries)==8
    geometric=P06/'actual-image-curvature-fourform-grade12-geometric-manifest.json'
    inventory=P06/'actual-image-curvature-fourform-grade12-regular-hom-inventory.json'
    report={'schema':'p06-grade12-partial17-hook-manifest-v1','passed':True,
            'complete_regular_source_dimension':29,'calibrated_geometric_columns':9,
            'new_typed_hook_columns':entries,'remaining_untyped_channels':12,
            'complete_source_payload_export':False,'complete_constraint_rank':False,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (geometric,inventory)},
            'scope':'Eight exact typed nongeometric payloads for preliminary GPU screening after nine geometric calibrations. This is 17 of 29 regular source channels, not a complete family, selector result or physical-null image theorem.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),[(e['name'],e['terms']) for e in entries])


if __name__=='__main__':main()
