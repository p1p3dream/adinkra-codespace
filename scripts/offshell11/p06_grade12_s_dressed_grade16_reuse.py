#!/usr/bin/env python3
"""Bind five grade12 s-dressed regular channels to sealed grade16 streams."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
RUN=P06/'curvature-fourform-grade16-geometric-stream-v1'
SRC16=P06/'actual-image-curvature-fourform-grade16-full13-stream-rank.json'
Q3=P06/'actual-image-curvature-fourform-grade16-q3-theta22-20100-copies.json'
AUX=P06/'actual-image-curvature-fourform-grade16-aux-hook-cyclic.json'
INVENTORY=P06/'actual-image-curvature-fourform-grade12-regular-hom-inventory.json'
OUT=P06/'actual-image-curvature-fourform-grade12-five-s-dressed-grade16-reuse.json'


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    src16=json.loads(SRC16.read_text());q3=json.loads(Q3.read_text())
    aux=json.loads(AUX.read_text());inventory=json.loads(INVENTORY.read_text())
    assert all(x['passed'] for x in (src16,q3,aux,inventory))
    assert src16['complete_grade16_strict_regular_source_family'] and inventory['source_dimension']==29
    specs=[('q5-theta22-20100-copy1','q3-theta22-20100-copy1',10,'20100',5,3),
           ('q5-theta22-20100-copy3','q3-theta22-20100-copy3',10,'20100',5,3),
           ('q6-theta24-20010-copy1','aux-20010-theta24-copy1',8,'20010',6,4),
           ('q6-theta24-20010-copy2','aux-20010-theta24-copy2',8,'20010',6,4),
           ('q7-theta26-20100-copy1','aux-20100-theta26-copy1',6,'20100',7,5)]
    entries=[]
    for new,old,degree,label,qnew,qold in specs:
        assert old in src16['ordered_columns']
        theta=32-degree
        row=next(x for x in inventory['complete_irrep_rows']
                 if x['momentum_degree']==qnew and x['theta']==theta and x['irrep']==label)
        assert row['s_power']>=1 and qnew-qold==2
        if old.startswith('q3-'):
            copy=int(old.rsplit('copy',1)[1]);entry=next(x for x in q3['entries'] if x['archive_copy']==copy)
        else:
            copy=int(old.rsplit('copy',1)[1]);entry=next(x for x in aux['payloads']
                if x['copy']==copy and x['label']==label)
        payload=ROOT/entry['payload']
        assert sha(payload)==entry['payload_sha256']
        report_path=RUN/f'{old}.json';report=json.loads(report_path.read_text())
        assert report['passed'] and report['source_grade']==degree
        sparse=RUN/f'{old}.bin';normal_hash=sha(sparse)
        modes={}
        for mode in ('replay','memcheck','synccheck'):
            mode_binary=RUN/f'{old}-{mode}.bin'
            assert sha(mode_binary)==normal_hash
            assert sha(RUN/f'{old}-{mode}.json')==sha(report_path)
            if mode!='replay':
                assert (RUN/f'{old}-{mode}.log').read_text().strip().endswith('ERROR SUMMARY: 0 errors')
            modes[mode]=sha(mode_binary)
        mutation=RUN/f'{old}-mutation.bin'
        assert mutation.exists() and sha(mutation)!=normal_hash
        entries.append({'grade12_name':new,'grade16_stream_name':old,
                        'theta_degree':theta,'formal_degree':degree,
                        'momentum_degree_grade12':qnew,'momentum_degree_grade16':qold,
                        'extra_s_power':1,'irrep':label,
                        'payload':str(payload.relative_to(ROOT)),'payload_sha256':sha(payload),
                        'stream':str(sparse.relative_to(ROOT)),'stream_sha256':normal_hash,
                        'four_mode_identity':modes,'mutation_sha256':sha(mutation),
                        'source_report_sha256':sha(report_path)})
    receipt={'schema':'p06-grade12-five-s-dressed-grade16-reuse-v1','passed':True,
             'entries':entries,'momentum_polynomial_identity':'At the normalized nonnull input p=z, s=p²=1; multiplying a regular primitive source map by one s leaves its typed theta payload and all C_sigma/Fhat GPU rows exactly unchanged. This does not identify null jets.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SRC16,Q3,AUX,INVENTORY)},
             'scope':'Five exact grade12 regular source channels reuse sealed grade16 sparse streams at s=1. Source-level nonnull rank only; null heights and selector must be recomputed with the extra s factor.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),len(entries))


if __name__=='__main__':main()
