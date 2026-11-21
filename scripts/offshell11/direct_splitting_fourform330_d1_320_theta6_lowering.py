#!/usr/bin/env python3
"""Transport 77 abstract copies, supplying 105 physical channels via two 84s."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as transport

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta6_lowering.json'
PAYLOAD=BASE/'theta6_intertwiners.json.gz'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    summary={};payload={};bindings={}
    for label in ('36','84','126'):
        columns=[]
        for k in range(7):
            path=BASE/f'theta6_highest_k{k}_{label}.json'
            data=json.loads(path.read_text())
            bindings[str(path.relative_to(ROOT))]=sha(path)
            for index,seed in enumerate(data['basis']):
                columns.append({'radical_degree':k,'copy':index,'seed':seed})
        summary[label],payload[label]=transport.transport(label,columns)
        summary[label]['copy_labels']=[[row['radical_degree'],row['copy']]
                                       for row in columns]
    if ({label:summary[label]['copies'] for label in summary}
            != {'36':24,'84':28,'126':25}):
        raise AssertionError('degree-six character')
    encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta6-intertwiners-v1',
                        'modules':payload},separators=(',',':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    receipt={'schema':'direct-splitting-fourform330-320-theta6-lowering-v1',
             'passed':True,'modules':summary,'highest_bindings':bindings,
             'payload':str(PAYLOAD.relative_to(ROOT)),'payload_sha256':sha(PAYLOAD),
             'physical_scalar_channel_count':summary['36']['copies']+2*summary['84']['copies']+summary['126']['copies'],
             'boundary':'Complete 77 abstract copies and 105 physical scalar channels after the two external 84 branches are included. Alternate-path checks pass. Physical projected derivative and null momentum kernel remain separate.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'payload_sha256':sha(PAYLOAD),'copies':{k:v['copies']
                                                              for k,v in summary.items()},
                      'payload_bytes':PAYLOAD.stat().st_size}))


if __name__=='__main__':main()
