#!/usr/bin/env python3
"""Checkpointed Chevalley transport for one bounded theta-eight highest batch."""
import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as transport

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(2,3,4,5))
    parser.add_argument('label',choices=('36','84','126'))
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--count',type=int,default=4)
    args=parser.parse_args()
    source=BASE/f'theta8_highest_k{args.k}_{args.label}.json'
    data=json.loads(source.read_text())
    if not data['passed']:raise AssertionError('highest not passed')
    end=min(args.start+args.count,len(data['basis']))
    if args.start>=end:raise AssertionError('empty batch')
    structural_path=BASE/'theta8_structural_support.json'
    if structural_path.exists():
        structural=json.loads(structural_path.read_text())
        if (structural['passed'] and
                structural['possible_residual_coordinates'][str(args.k)][args.label]==0):
            stem=f'theta8_transport_k{args.k}_{args.label}_{args.start}_{end}'
            binary=BASE/f'{stem}.json.gz';receipt=BASE/f'{stem}.json'
            encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta8-skipped-transport-v1',
                                'rows':[]},separators=(',',':')).encode()
            with binary.open('wb') as raw:
                with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
                    gz.write(encoded)
            report={'schema':'direct-splitting-fourform330-320-theta8-transport-v1',
                    'passed':True,'k':args.k,'label':args.label,
                    'copies':list(range(args.start,end)),
                    'skipped_by_structural_support':True,
                    'highest_sha256':sha(source),
                    'structural_sha256':sha(structural_path),
                    'payload':str(binary.relative_to(ROOT)),
                    'payload_sha256':sha(binary),
                    'boundary':'No Chevalley transport was performed. The bound structural-support receipt proves these channels vanish only on the existing theta-seven residual coordinate support; off-support cancellation remains open.'}
            receipt.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
            print(json.dumps({'receipt':str(receipt.relative_to(ROOT)),
                              'sha256':sha(receipt),
                              'skipped_by_structural_support':True,
                              'copies':end-args.start}),flush=True)
            return
    columns=[{'radical_degree':args.k,'copy':j,'seed':data['basis'][j]}
             for j in range(args.start,end)]
    summary,payload=transport.transport(args.label,columns)
    stem=f'theta8_transport_k{args.k}_{args.label}_{args.start}_{end}'
    binary=BASE/f'{stem}.json.gz'
    receipt=BASE/f'{stem}.json'
    encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta8-transport-payload-v1',
                        'k':args.k,'label':args.label,'copies':list(range(args.start,end)),
                        'rows':payload},separators=(',',':')).encode()
    with binary.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    report={'schema':'direct-splitting-fourform330-320-theta8-transport-v1',
            'passed':True,'k':args.k,'label':args.label,
            'copies':list(range(args.start,end)),'summary':summary,
            'highest_sha256':sha(source),
            'payload':str(binary.relative_to(ROOT)),'payload_sha256':sha(binary),
            'boundary':'One exact external Chevalley transport batch, with alternate-path checks. Physical inverse invariant and P320 projected image separate.'}
    receipt.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(receipt.relative_to(ROOT)),
                      'sha256':sha(receipt),'payload_sha256':sha(binary),
                      'payload_bytes':binary.stat().st_size,
                      'support_by_copy':summary['support_by_copy']}),flush=True)


if __name__=='__main__':main()
