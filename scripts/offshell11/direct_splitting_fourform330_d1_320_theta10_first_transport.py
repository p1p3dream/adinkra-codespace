#!/usr/bin/env python3
"""Bounded exact transport of one theta-ten k3/type126 source channel."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
HIGHEST=BASE/'theta10_source_highest_k3_126.json'
OUT=BASE/'theta10_source_k3_126_copy0_transport.json'
PAYLOAD=BASE/'theta10_source_k3_126_copy0_transport.json.gz'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    data=json.loads(HIGHEST.read_text())
    if not data['passed'] or data['multiplicity']!=23:
        raise AssertionError('highest source')
    seed=data['basis'][0]
    summary,payload=lowering.transport('126',[{'radical_degree':3,'copy':0,'seed':seed}])
    if summary['dimension']!=126 or summary['copies']!=1:
        raise AssertionError('transport shape')
    encoded=json.dumps({'schema':'direct-splitting-fourform330-theta10-one-transport-payload-v1',
                        'radical_degree':3,'external_type':'126','copy':0,
                        'rows':payload},separators=(',',':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    report={'schema':'direct-splitting-fourform330-theta10-one-transport-v1',
            'passed':True,'radical_degree':3,'external_type':'126','copy':0,
            'summary':summary,'payload':str(PAYLOAD.relative_to(ROOT)),
            'payload_sha256':sha(PAYLOAD),'payload_bytes':PAYLOAD.stat().st_size,
            'bindings':{str(HIGHEST.relative_to(ROOT)):sha(HIGHEST)},
            'boundary':'One exact abstract external126-to-theta10 intertwiner only. Physical frame/coevaluation, projected-D target pairing and first-lift system remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'support':summary['support_by_copy'][0],
                      'payload_bytes':PAYLOAD.stat().st_size}),flush=True)


if __name__=='__main__':main()
